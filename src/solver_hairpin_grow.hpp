#pragma once
#include "solver_mfe.hpp"
#include <array>
#include <map>
#include <tuple>

// Single-state Growth / SparseGrowth / LongGrowth from p1_16648752_agent_g02.
// Pair indices are global (zero based). A fragment string starts at its
// enclosing left index. The exterior is represented by index -1.
namespace rnanvil::hairpin_grow {
using Counts = std::array<int, 3>; // GC, AU, GU
using std::string;
using std::vector;
inline constexpr const char* pairs[] = {"GC","CG","AU","UA","GU","UG"};

struct Fragment {
    string s;
    Counts count{};
    double cost = 0;
    double rank = 0;
    int end = -1;
    bool stable = false;
};
using Pool = vector<Fragment>;

struct Record {
    string s, fold;
    double gap, et;
    int bp;
    double score(bool fine = false) const {
        return gap + (fine ? .0001 : .005)*bp + (fine ? .002 : .043)*std::sqrt(bp);
    }
};

// With three classes every nontrivial subset is a singleton or its
// complement. Forced/possible counts thus cover all Hall inequalities.
struct Capacity {
    Counts forced{}, possible{};
    int n = 0;
    void add(int mask, int sign = 1) {
        n += sign;
        for (int k = 0; k < 3; ++k) {
            forced[k] += sign * (mask == (1 << k));
            possible[k] += sign * !!(mask & (1 << k));
        }
    }
    bool fits(const Counts& used, const QuotaBounds& q) const {
        int least = 0, most = 0;
        for (int k = 0; k < 3; ++k) {
            int a = std::max(forced[k], q.lo[k]-used[k]);
            int b = std::min(possible[k], q.hi[k]-used[k]);
            if (a > b) return false;
            least += a;
            most += b;
        }
        return least <= n && n <= most;
    }
};

class Growth {
    const Puzzle& p;
    const TargetGraph& g;
    const vector<int>& pt;
    const StateSpec& st;
    EngineHub& hub;
    const bool v1;
    const QuotaBounds q;
    double start, deadline;
    std::atomic<bool>& stop;
    SolveOutcome& out;
    const uint64_t stream;
    std::mt19937_64 rng;
    vector<int> owner, parent, mask;
    vector<vector<int>> domain, dots;
    vector<double> need, donor;
    vector<Capacity> outside;
    vector<Pool> pools;
    vector<Counts> budget;
    vector<Record> elite;
    std::unordered_set<string> seen;
    vector<short> S, S1, target;
    struct Rival {
        string fold;
        vector<short> table;
        vector<std::pair<int,int>> extra;
        double bonus;
    };
    std::deque<Rival> rivals;
    bool watson_crick = false;
    const char* stage = "hg_grow";

    bool done() const { return stop.load(std::memory_order_relaxed) || now_sec() >= deadline; }
    double random() { return std::generate_canonical<double, 53>(rng); }
    int pick(int n) { return int(rng() % n); }
    int right(int i) const { return i < 0 ? p.n : pt[i]; }
    const vector<int>& kids(int i) const { return g.children[i+1]; }
    bool branch(int i) const { return parent[i] < 0 || kids(parent[i]).size() > 1; }
    bool run_ok(const string& s) const { return !q.has_consec || check_consec_ok(s,p.con.max_consec); }
    bool site(int a, int b) const {
        for (int x : st.site_raw) if (a <= x && x <= b) return true;
        return false;
    }
    void progress(const char* name) {
        stage = name;
        emit_wasm_progress(out.evals,out.seq.empty() ? p.n : out.bp,out.gap,start,name,out.seq);
    }
    int kind(const string& s, int i) const { return pair_kind(s[i],s[pt[i]]); }
    void put(string& s, int i, int code) const {
        s[i] = pairs[code][0];
        s[pt[i]] = pairs[code][1];
    }
    Counts counts(const string& s) const {
        Counts c{};
        count_pairs(s,pt,c[0],c[1],c[2]);
        return c;
    }
    // V2's string API rebuilds parameters on every call. Keep local
    // scratch separate from the full-strand rival screen's encoding.
    vector<short> local_s, local_s1, local_pt;
    string last_structure;
    double energy(const string& s, const string& t) {
        if (v1) return hub.v1.energy(s,t);
        if (!hub.v2.has_energy_pt()) return hub.v2.energy(s,t);
        if (last_structure != t) {
            Vienna1Engine::pt0_to_pt1(pair_table(t),local_pt);
            last_structure = t;
        }
        Vienna1Engine::encode_seq(s,local_s,local_s1);
        return .01*hub.v2.energy_pt_cc(s,local_pt.data(),local_s.data(),local_s1.data());
    }
    double encoded(const string& s, vector<short>& table, const string& t) {
        if (v1 && hub.v1.has_energy_pt()) return .01*hub.v1.energy_pt_cc(s,table.data(),S.data(),S1.data());
        if (!v1 && hub.v2.has_energy_pt()) return .01*hub.v2.energy_pt_cc(s,table.data(),S.data(),S1.data());
        return energy(s,t);
    }
    double target_energy(const string& s) {
        Vienna1Engine::encode_seq(s,S,S1);
        return encoded(s,target,st.target)-state_bonus_mag(pt,st);
    }

    bool init_tree() {
        build_pair_leverage(p,g,need,donor);
        Vienna1Engine::pt0_to_pt1(pt,target);
        Capacity all;
        int enclosing = -1;
        for (int i = 0; i < p.n; ++i) {
            int j = pt[i];
            if (j < 0) {
                owner[i] = enclosing;
                dots[enclosing+1].push_back(i);
            } else if (j > i) {
                parent[i] = enclosing;
                enclosing = owner[i] = owner[j] = i;
                for (int w = 0; w < 6; ++w) {
                    if ((p.locked[i] && p.begin_seq[i] != pairs[w][0]) ||
                        (p.locked[j] && p.begin_seq[j] != pairs[w][1])) continue;
                    domain[i].push_back(w);
                    mask[i] |= 1 << (w/2);
                }
                if (!mask[i] || j-i < 4) return false;
                all.add(mask[i]);
                if (j-i == 4) need[i] += 2;
                if (kids(i).size() > 1 || branch(i)) need[i] += .95;
                if (domain[i].size() < 6) need[i] += .35;
            } else enclosing = parent[j];
        }
        if (!all.fits({},q)) return false;
        // At the closing base, subtract the prefix preceding this
        // subtree from the cumulative capacity to obtain its complement.
        Capacity prefix;
        for (int x = 0; x < p.n; ++x) {
            int i = pt[x];
            if (i > x) {
                outside[x] = prefix;
                prefix.add(mask[x]);
            } else if (i >= 0) {
                outside[i].n += all.n-prefix.n;
                for (int k = 0; k < 3; ++k) {
                    outside[i].forced[k] += all.forced[k]-prefix.forced[k];
                    outside[i].possible[k] += all.possible[k]-prefix.possible[k];
                }
            }
        }
        return true;
    }

    // Reserve scarce GC for short or interrupted arms. Assign GU last, in
    // the deepest remaining stacks. A half-lock can force a different order.
    string allocate() {
        string s(p.n,'A');
        for (int i : g.unpaired_0) if (p.locked[i]) s[i] = p.begin_seq[i];
        vector<std::pair<double,int>> order;
        Capacity free;
        for (auto [i,j] : g.pairs_0) {
            order.emplace_back(need[i]-.13*donor[i]+random()*.7,i);
            free.add(mask[i]);
        }
        std::sort(order.rbegin(),order.rend());
        Counts used{};
        for (auto [weight,i] : order) {
            free.add(mask[i],-1);
            int best = -1;
            double value = 1e9;
            for (int w : domain[i]) {
                Counts trial = used;
                ++trial[w/2];
                if (!free.fits(trial,q)) continue;
                put(s,i,w);
                double cost = w/2 + random()*.45;
                if (q.has_consec && (!consec_ok_at(s,i,p.con.max_consec) ||
                                     !consec_ok_at(s,pt[i],p.con.max_consec))) cost += 3;
                if (cost < value) { best = w; value = cost; }
            }
            if (best < 0) return {};
            put(s,i,best);
            ++used[best/2];
        }
        set_budget(s);
        return s;
    }

    void set_budget(const string& s) {
        for (auto it = g.pairs_0.rbegin(); it != g.pairs_0.rend(); ++it) {
            int i = it->first;
            budget[i] = {};
            ++budget[i][kind(s,i)];
            for (int child : kids(i))
                for (int k = 0; k < 3; ++k) budget[i][k] += budget[child][k];
        }
    }

    // Restore the three counts after replacing [a,b]. Move a surplus
    // through one or two unlocked donors (G:* and U:* may require a relay).
    // Keep the graft intact. All proposed changes are checked at both seams.
    bool balance(string& s, int a, int b, bool preserve = false, Counts goal = {}) {
        Counts c = counts(s);
        auto loss = [&](Counts x) {
            if (!preserve) return q.pair_viol(x.data());
            return std::abs(x[0]-goal[0])+std::abs(x[1]-goal[1])+std::abs(x[2]-goal[2]);
        };
        while (loss(c)) {
            if (done()) return false;
            struct Edit { double cost = 1e8; int i = -1, w = -1; };
            Edit change[3][3];
            for (auto [i,j] : g.pairs_0) {
                if (a <= i && i <= b) continue;
                int old = kind(s,i);
                for (int w : domain[i]) {
                    int k = w/2;
                    if (k == old) continue;
                    double cost = (k-old)*(.65*need[i]-.16*donor[i]) + random()*1.6;
                    if (pairs[w][0] != s[i] && pairs[w][1] != s[j]) cost += .28;
                    if (q.has_consec) {
                        char l = s[i], r = s[j];
                        put(s,i,w);
                        if (!consec_ok_at(s,i,p.con.max_consec) || !consec_ok_at(s,j,p.con.max_consec)) cost += 20;
                        s[i] = l; s[j] = r;
                    }
                    if (cost < change[old][k].cost) change[old][k] = {cost,i,w};
                }
            }
            Edit first, second;
            double best = 1e7;
            for (int u = 0; u < 3; ++u) for (int v = 0; v < 3; ++v) {
                Counts next = c;
                --next[u]; ++next[v];
                int delta = loss(next)-loss(c);
                if (delta >= 0) continue;
                int m = 3-u-v;
                double direct = change[u][v].cost + 10*delta;
                double relay = change[u][m].cost + change[m][v].cost + 10*delta + 3;
                if (direct < best) { best = direct; first = change[u][v]; second = {}; }
                if (relay < best) { best = relay; first = change[u][m]; second = change[m][v]; }
            }
            if (first.i < 0) return false;
            for (auto e : {first,second}) if (e.i >= 0) {
                --c[kind(s,e.i)]; ++c[e.w/2];
                put(s,e.i,e.w);
            }
        }
        return run_ok(s);
    }

    string normalize(string s) {
        if (int(s.size()) != p.n) return {};
        for (int i = 0; i < p.n; ++i) {
            s[i] = p.locked[i] ? p.begin_seq[i] : std::toupper(static_cast<unsigned char>(s[i]));
            if (s[i] == 'T') s[i] = 'U';
            if (base_code(s[i]) < 0) return {};
        }
        for (auto [i,j] : g.pairs_0) if (kind(s,i) < 0) put(s,i,domain[i][pick(domain[i].size())]);
        if (q.has_consec) {
            for (int pass = 0; pass < 8 && !run_ok(s); ++pass) {
                for (int x = 0; x < p.n; ++x) if (!p.locked[x] && !consec_ok_at(s,x,p.con.max_consec)) {
                    if (pt[x] < 0) s[x] = "ACGU"[pick(4)];
                    else {
                        int i = owner[x];
                        put(s,i,domain[i][pick(domain[i].size())]);
                    }
                }
            }
        }
        return balance(s,0,-1) ? s : string{};
    }

    bool fold(const string& s, string& pred, double& e) {
        return v1 ? hub.v1.fold(s,pred,e) : hub.v2.fold(s,pred,e);
    }

    // A positive-energy intermediate can still be essential in a stack.
    // Test the real slice first, then condition on the enclosing pair as
    // in Growth.conditional. V2 uses a GC clamp to stay in process.
    int trace(int i, const string& s, const string& t) {
        int j = pt[i];
        if (site(i,j)) return 0; // unverified until the full ligand-aware fold
        string f;
        double e;
        if (fold(s,f,e) && f == t) return 2;
        if (branch(i)) {
            bool l = i && pt[i-1] < 0 && !site(i-1,i-1);
            bool r = j+1 < p.n && pt[j+1] < 0 && !site(j+1,j+1);
            if (l || r) {
                string a = l ? string(1,p.locked[i-1] ? p.begin_seq[i-1] : 'A') : "";
                string b = r ? string(1,p.locked[j+1] ? p.begin_seq[j+1] : 'A') : "";
                if (fold(a+s+b,f,e) && f == string(l,'.')+t+string(r,'.')) return 2;
            }
        }
        if (v1) {
            int n = int(s.size());
            if (hub.v1.fold_site("G"+s+"C",1,2,n+2,n+1,10000,f,e) && f == "("+t+")") return 1;
        } else if (fold("GCG"+s+"CGC",f,e) && f == "((("+t+")))") return 1;
        return 0;
    }

    // Enumerate short loops. Only terminal mismatches vary in long loops.
    vector<string> words(int i) {
        const auto& d = dots[i+1];
        string a(d.size(),'A');
        vector<int> vary;
        for (int z = 0; z < int(d.size()); ++z) {
            int x = d[z];
            if (p.locked[x]) a[z] = p.begin_seq[x];
            else if (d.size() <= 5 || pt[x-1] >= 0 || pt[x+1] >= 0) vary.push_back(z);
        }
        if (kids(i).empty() && d.size() == 3 && vary.size() == 3 && !q.has_consec)
            return {"AAA","AAC","CAA","ACA"};
        vector<string> ans;
        int n = 1 << (2*int(vary.size()));
        for (int z = 0; z < n; ++z) {
            int v = z;
            for (int x : vary) { a[x] = "AGUC"[v%4]; v /= 4; }
            if (q.has_consec) {
                for (int k = 1; k < int(d.size()); ++k)
                    if (!p.locked[d[k]] && d[k-1]+1 == d[k] && !consec_ok_at(a,k,p.con.max_consec))
                        a[k] = "AGUC"[pick(4)];
            }
            ans.push_back(a);
        }
        return ans;
    }

    // SparseGrowth.link: a capped child suffices to tabulate the incremental
    // energy for all assignments of a hairpin, stack, bulge or interior loop.
    struct Link { double cost; string left, right; };
    std::map<std::tuple<int,int,int>,vector<Link>> link_cache;
    vector<Link> links(int i, int w, int inner, const vector<string>& options) {
        bool leaf = inner < 0;
        int x = leaf ? pt[i]-i-1 : kids(i)[0]-i-1;
        int y = int(dots[i+1].size())-x;
        string cap, t = "("+string(x,'.');
        double base = 0;
        if (!leaf) {
            cap = string(1,pairs[inner][0])+"AAA"+pairs[inner][1];
            base = energy(cap,"(...)");
            t += "(...)";
        }
        t += string(y,'.')+")";
        vector<Link> ans;
        for (const string& word : options) {
            string l = pairs[w][0]+word.substr(0,x), r = word.substr(x)+pairs[w][1];
            double e = energy(l+cap+r,t)-base;
            for (char c : word) e += c == 'A' ? 0 : c == 'C' ? .52 : c == 'U' ? .22 : .09;
            ans.push_back({e,l,r});
        }
        std::sort(ans.begin(),ans.end(),[](const Link& a,const Link& b){return a.cost < b.cost;});
        if (ans.size() > 24) ans.resize(24);
        return ans;
    }

    const vector<Link>& library(int i, int outer, int inner) {
        auto& lib = link_cache[{i,outer,inner}];
        if (lib.empty()) lib = links(i,outer,inner,words(i));
        return lib;
    }

    double deviation(const Counts& c, int i) const {
        return std::abs(c[0]-budget[i][0]) + .75*std::abs(c[2]-budget[i][2]);
    }
    static bool by_rank(const Fragment& a, const Fragment& b) { return a.rank < b.rank; }

    Pool extend(int i) {
        Pool trials;
        auto wrap = [&](const Fragment& f) {
            for (int w : domain[i]) {
                if (watson_crick && w >= 4 && (mask[i]&3)) continue;
                Counts c = f.count;
                ++c[w/2];
                if (!outside[i].fits(c,q)) continue;
                const auto& lib = library(i,w,f.end);
                for (const auto& link : lib) {
                    if (link.cost > lib.front().cost+1.8) break;
                    string s = link.left+f.s+link.right;
                    if (!run_ok(s)) continue;
                    double e = f.cost + link.cost;
                    if (w/2 == 2 && q.lo[2]) e -= .17;
                    if (w == f.end && s.size() > 3 && s[0] == s[2]) e += .45;
                    if (w/2 == 2 && (w^1) == f.end) e += .6;
                    trials.push_back({std::move(s),c,e,e+random()*.65,w});
                }
            }
        };
        if (kids(i).empty()) wrap(Fragment{});
        else for (auto& f : pools[kids(i)[0]]) {
            if (done()) break;
            wrap(f);
        }
        return trials;
    }

    // Draw combinations from distinct branch pools, resampling symmetric
    // arms. The exterior uses the same join without a closing pair.
    Pool join(int i, int attempts) {
        Pool result;
        int a = std::max(i,0), b = std::min(right(i),p.n-1);
        string t = st.target.substr(a,b-a+1);
        for (int k : kids(i)) if (pools[k].empty()) return {};
        std::unordered_set<string> unique;
        for (int it = 0; it < attempts && !done(); ++it) {
            string s(t.size(),'A');
            Counts c{};
            double penalty = 0;
            for (int x : dots[i+1]) {
                char v = p.locked[x] ? p.begin_seq[x] : 'A';
                if (!p.locked[x] && it%3 && (q.has_consec || random() < .22)) v = "AAGGU"[pick(5)];
                s[x-a] = v;
                if (v != 'A') penalty += .18;
            }
            const Fragment* prev = nullptr;
            for (int k : kids(i)) {
                const auto& pool = pools[k];
                const Fragment* best = nullptr;
                double value = 1e9;
                for (int n = 0; n < 5; ++n) {
                    const auto& f = pool[it == 0 ? 0 : int(random()*random()*pool.size())];
                    double score = random()*2 + (f.stable ? 0 : 1.8);
                    if (prev) {
                        if (prev->s == f.s) score += 4;
                        if ((prev->end&1) == (f.end&1)) score += .55;
                    }
                    if (it%4) score += .55*deviation(f.count,k);
                    if (score < value) { best = &f; value = score; }
                }
                for (int h = 0; h < 3; ++h) c[h] += best->count[h];
                s.replace(k-a,best->s.size(),best->s);
                if (prev && prev->s == best->s) penalty += 1.3;
                prev = best;
            }
            int w = -1;
            if (i >= 0) {
                w = domain[i][it%domain[i].size()];
                ++c[w/2];
                if (!outside[i].fits(c,q)) continue;
                s.front() = pairs[w][0]; s.back() = pairs[w][1];
            } else if (q.pair_viol(c.data())) {
                if (!balance(s,0,-1)) continue;
                c = counts(s);
            }
            if (!run_ok(s) || !unique.insert(s).second) continue;
            double e = energy(s,t)+penalty;
            result.push_back({std::move(s),c,e,e+random()*.55,w});
        }
        return result;
    }

    // Keep diversity by (GC, GU, closing orientation). Do not discard a
    // weak triloop solely because it needs its sibling and enclosing pair.
    Pool grow(int i, int width) {
        int len = pt[i]-i+1;
        bool junction = kids(i).size() > 1;
        Pool trials = junction ? join(i,1200) : extend(i);
        if (trials.empty()) return {};
        string t = st.target.substr(i,len);
        // Delay traceback in uninterrupted long stacks until the next
        // helix boundary, as in LongGrowth.beam.
        bool check = branch(i) || junction || !dots[i+1].empty() || len <= 35 ||
                     (parent[i] >= 0 && !dots[parent[i]+1].empty());
        bool ligand = site(i,pt[i]);
        // The competing structure with one child closing pair removed
        // exposes weak bulges and unsupported junctions before traceback.
        vector<string> drops;
        if (!ligand && (junction || !dots[i+1].empty())) {
            for (int k : kids(i)) {
                string d = t;
                d[k-i] = d[pt[k]-i] = '.';
                drops.push_back(std::move(d));
            }
        }
        for (auto& f : trials) {
            // Remove the average energy advantage of extra GC before
            // comparing budgets, as in LongGrowth.compete.
            f.rank += 2.1*f.count[0] + .95*deviation(f.count,i);
        }
        std::sort(trials.begin(),trials.end(),by_rank);
        using Key = std::tuple<int,int,int>;
        std::map<Key,int> kept, attempts;
        Pool good, weak;
        int cap = len > 160 ? 12 : len > 80 ? 30 : 120;
        int probes = 0;
        for (auto& f : trials) {
            if (done() || int(good.size()) >= cap) break;
            Key key{f.count[0],f.count[2],f.end};
            if (kept[key] >= width || attempts[key]++ >= 12*width) continue;
            int status = 1;
            if (check && !ligand) {
                if (!drops.empty()) {
                    double e = energy(f.s,t);
                    bool beaten = false;
                    for (const auto& d : drops) if (energy(f.s,d) < e-.001) {
                        beaten = true;
                        break;
                    }
                    if (beaten) {
                        f.rank += 8;
                        weak.push_back(std::move(f));
                        continue;
                    }
                }
                if (++probes > (len > 160 ? 14 : len > 80 ? 54 : 320)) break;
                status = trace(i,f.s,t);
            }
            f.stable = status == 2;
            if (!status || (check && branch(i) && !ligand && !f.stable)) {
                f.rank += status ? 2.5 : 6;
                weak.push_back(std::move(f));
                continue;
            }
            ++kept[key];
            good.push_back(std::move(f));
        }
        if (good.empty()) {
            std::sort(weak.begin(),weak.end(),by_rank);
            for (auto& f : weak) {
                if (kept[{f.count[0],f.count[2],f.end}]++ >= width) continue;
                good.push_back(std::move(f));
                if (int(good.size()) >= cap) break;
            }
        }
        return good;
    }

    // Each entry remembers only off-target pairs for the compatibility
    // check. Target pairs remain canonical through every edit.
    void remember(const string& f) {
        for (auto it = rivals.begin(); it != rivals.end(); ++it) if (it->fold == f) {
            Rival r = std::move(*it);
            rivals.erase(it);
            rivals.push_front(std::move(r));
            return;
        }
        auto alt = pair_table(f);
        Rival r;
        r.fold = f;
        Vienna1Engine::pt0_to_pt1(alt,r.table);
        r.bonus = state_bonus_mag(alt,st);
        for (int i = 0; i < p.n; ++i)
            if (alt[i] > i && alt[i] != pt[i]) r.extra.emplace_back(i,alt[i]);
        rivals.push_front(std::move(r));
        if (rivals.size() > 64) rivals.pop_back();
    }

    double rival_energy(const string& s, Rival& r, bool project) {
        string f;
        for (auto [i,j] : r.extra) if (!is_canonical(s[i],s[j])) {
            if (!project) return 1e8;
            if (f.empty()) f = r.fold;
            f[i] = f[j] = '.';
        }
        if (f.empty()) return encoded(s,r.table,r.fold)-r.bonus;
        return energy(s,f) - (st.type == "aptamer" ? state_bonus_mag(pair_table(f),st) : 0);
    }

    bool evaluate(const string& s, Record& rec) {
        if (s.empty() || done() || !run_ok(s) || q.pair_viol(counts(s).data())) return false;
        if (!all_target_pairs_canonical(s,g.pairs_0)) return false;
        if (seen.size() > 32768) seen.clear();
        if (!seen.insert(s).second) return false;
        auto ev = hub.evaluate(p,s,true);
        ++out.evals;
        if (ev.preds.empty() || int(ev.preds[0].size()) != p.n) return false;
        rec = {s,ev.preds[0],ev.gap,ev.e_targets[0],ev.bp};
        bool solved = ev.solved && ev.bp == 0;
        if (solved || out.seq.empty() || ev.bp < out.bp || (ev.bp == out.bp && ev.gap < out.gap)) {
            out.solved = solved;
            out.seq = s; out.bp = ev.bp; out.gap = ev.gap;
            out.stage = stage; out.reasons = ev.reasons;
            if (solved) stop.store(true,std::memory_order_relaxed);
        }
        emit_wasm_progress(out.evals,out.bp,out.gap,start,stage,out.seq,solved);
        if (!solved) {
            remember(rec.fold);
            auto it = std::lower_bound(elite.begin(),elite.end(),rec,[](const Record& a,const Record& b){
                return a.score() < b.score();
            });
            elite.insert(it,rec);
            if (elite.size() > 12) elite.pop_back();
        }
        return true;
    }

    // Ascend to the first target interval enclosing both endpoints of
    // each missing/extra pair. An exterior rival can span several arms.
    vector<int> defects(const Record& cur, vector<int>& active) {
        auto alt = pair_table(cur.fold);
        vector<int> roots;
        vector<bool> touched(p.n);
        auto touch = [&](int x) {
            if (x < 0 || x >= p.n) return;
            int u = pt[x] < 0 ? x : owner[x];
            if (touched[u] || (pt[u] < 0 ? p.locked[u] : domain[u].size() < 2)) return;
            touched[u] = true;
            active.push_back(u);
        };
        for (int x = 0; x < p.n; ++x) if (pt[x] != alt[x]) {
            for (int y = x-1; y <= x+1; ++y) touch(y);
            for (int y : {pt[x],alt[x]}) if (y > x) {
                int k = owner[x];
                while (k >= 0 && pt[k] < y) k = parent[k];
                if (k >= 0) {
                    roots.push_back(k);
                    if (parent[k] >= 0) touch(parent[k]);
                    for (int j : kids(k)) touch(j);
                }
                else for (int b : kids(-1)) if (b <= y && pt[b] >= x) roots.push_back(b);
            }
        }
        std::sort(roots.begin(),roots.end(),[&](int a,int b){
            return std::make_pair(pt[a]-a,a) < std::make_pair(pt[b]-b,b);
        });
        roots.erase(std::unique(roots.begin(),roots.end()),roots.end());
        return roots;
    }

    // Rebuild the affected branch in postorder, leaving disjoint siblings
    // alone. During polish-only runs only these local pools are constructed.
    void regrow(int root) {
        for (auto it = g.pairs_0.rbegin(); it != g.pairs_0.rend() && !done(); ++it) {
            int i = it->first;
            if (i < root || i > pt[root]) continue;
            if (i != root && !pools[i].empty()) continue;
            auto fresh = grow(i,6);
            if (!fresh.empty()) pools[i] = std::move(fresh);
        }
    }

    // Rebuild both sides of a missing pair simultaneously. A stable
    // interior cap cancels when comparing the same loop with/without i.
    // This can cross a barrier that no single mismatch or pair flip can.
    template<class Add>
    void bridge(int i, const Record& cur, Add& add) {
        int u = parent[i];
        if (u < 0 || kids(u).size() != 1 || kids(i).size() != 1) return;
        int v = kids(i)[0];
        if (dots[u+1].empty() && dots[i+1].empty()) return;
        string t = st.target.substr(u,v-u+1)+"..."+st.target.substr(pt[v],pt[u]-pt[v]+1);
        string drop = t;
        drop[i-u] = drop[t.size()-1-(pt[u]-pt[i])] = '.';
        Counts old = counts(cur.s);
        struct Choice { double rank; string seq; };
        vector<Choice> options;
        for (int a : domain[u]) for (int b : domain[i]) for (int c : domain[v]) {
            if (done()) return;
            if (!q.hi[a/2] || !q.hi[b/2] || !q.hi[c/2]) continue;
            const auto& ab = library(u,a,b);
            const auto& bc = library(i,b,c);
            for (int trial = 0; trial < 4; ++trial) {
                const Link& x = ab[trial ? pick(ab.size()) : 0];
                const Link& y = bc[trial ? pick(bc.size()) : 0];
                string l = x.left+y.left+pairs[c][0];
                string r = pairs[c][1]+y.right+x.right;
                string z = l+"AAA"+r;
                if (!site(u,pt[u]) && energy(z,t) > energy(z,drop)+.001) continue;
                string s = cur.s;
                s.replace(u,l.size(),l);
                s.replace(pt[v],r.size(),r);
                if (!balance(s,u,pt[u],trial%2,old)) continue;
                options.push_back({target_energy(s)+random()*1.5,std::move(s)});
            }
        }
        std::sort(options.begin(),options.end(),[](auto& a,auto& b){return a.rank < b.rank;});
        int limit = std::min(32,int(options.size()));
        for (int j = 0; j < limit && !done(); ++j) {
            const string& s = options[j].seq;
            int n = pt[u]-u+1;
            if (n < 90 && !site(u,pt[u]) && !trace(u,s.substr(u,n),st.target.substr(u,n))) continue;
            add(s,-.34);
        }
    }

    struct Proposal { double rank; string s; };
    vector<Proposal> propose(const Record& cur, bool fine, int step) {
        vector<int> active;
        auto roots = defects(cur,active);
        Counts old = counts(cur.s);
        vector<Proposal> batch;
        std::unordered_set<string> tried;
        remember(cur.fold);
        Vienna1Engine::encode_seq(cur.s,S,S1);
        vector<Rival*> refs;
        for (auto& r : rivals) {
            if (refs.size() >= 8) break;
            if (refs.empty() || rival_energy(cur.s,r,false) < cur.et+2.0) refs.push_back(&r);
        }
        auto add = [&](string s, double bias = 0.) {
            if (s == cur.s || !run_ok(s) || seen.count(s) || !tried.insert(s).second) return;
            double et = target_energy(s);
            double worst = 0, first = 0;
            for (auto r : refs) {
                double gap = et-rival_energy(s,*r,true);
                if (r == refs.front()) first = gap;
                worst = std::max(worst,gap+.12);
                if (worst > cur.gap+(fine ? .46 : 1.15)) return;
            }
            double cost = worst + .09*(et-cur.et)+.08*std::max(first,-3.)+bias;
            for (char c : s) cost += c == 'G' ? .095 : c == 'C' ? .05 : c == 'U' ? .055 : 0;
            batch.push_back({cost+random()*(fine ? .24 : .4),std::move(s)});
        };

        if (!roots.empty() && step%3 == 0) {
            int k = roots[step == 0 ? 0 : pick(roots.size())];
            if (step%21 == 0 && cur.bp <= 6) bridge(k,cur,add);
            int up = step == 0 ? 0 : pick(5);
            while (up-- && parent[k] >= 0) k = parent[k];
            if (pt[k]-k < 140 && (pools[k].empty() || step%45 == 0)) regrow(k);
            const auto& pool = pools[k];
            for (int z = 0; z < std::min(48,int(pool.size())*3) && !done(); ++z) {
                const auto& f = pool[z < int(pool.size()) ? z : pick(pool.size())];
                string s = cur.s;
                s.replace(k,f.s.size(),f.s);
                if (balance(s,k,pt[k],z%2,old)) add(std::move(s),-.28);
            }
        }

        if (active.empty() || random() < .25)
            for (int n = 0; n < 12; ++n) {
                int x = pick(p.n);
                if (pt[x] >= 0 || !p.locked[x]) active.push_back(pt[x] < 0 ? x : owner[x]);
            }
        std::shuffle(active.begin(),active.end(),rng);
        if (active.size() > 32) active.resize(32);
        vector<int> by_kind[3];
        for (auto [i,j] : g.pairs_0) by_kind[kind(cur.s,i)].push_back(i);
        for (int i : active) {
            if (done()) break;
            if (pt[i] < 0) {
                for (char x : std::string("AGUC")) {
                    string s = cur.s; s[i] = x; add(std::move(s));
                }
                continue;
            }
            int a = kind(cur.s,i);
            for (int w : domain[i]) {
                int b = w/2;
                string s = cur.s;
                put(s,i,w);
                if (s == cur.s) continue;
                if (q.kind_allowed_single(a,b,old.data())) add(s);
                if (a == b || by_kind[b].empty()) continue;
                for (int n = 0; n < (fine ? 4 : 2); ++n) {
                    int j = by_kind[b][pick(by_kind[b].size())];
                    for (int v : domain[j]) if (v/2 == a) {
                        string z = s; put(z,j,v); add(std::move(z));
                    }
                }
            }
        }
        for (int trial = 0; trial < (fine ? 64 : 32) && !active.empty() && !done(); ++trial) {
            string s = cur.s;
            int n = 2+pick(3);
            while (n--) {
                int i = active[pick(active.size())];
                if (pt[i] < 0) s[i] = "AGUC"[pick(4)];
                else if (random() < .6 && !p.locked[i] && !p.locked[pt[i]]) std::swap(s[i],s[pt[i]]);
                else put(s,i,domain[i][pick(domain[i].size())]);
            }
            if (balance(s,0,-1)) add(std::move(s));
        }
        std::sort(batch.begin(),batch.end(),[](auto& a,auto& b){return a.rank < b.rank;});
        return batch;
    }

    void refine(Record cur, int steps, bool fine) {
        progress(fine ? "hg_polish" : "hg_reconcile");
        int stale = 0;
        for (int n = 0; n < steps && !done(); ++n) {
            auto batch = propose(cur,fine,n);
            Record next{};
            int probes = 0;
            for (auto& b : batch) {
                if (done()) return;
                Record r;
                if (!evaluate(b.s,r)) continue;
                if (next.s.empty() || r.score(fine) < next.score(fine)) next = std::move(r);
                if (++probes >= (fine ? 2 : 3) || next.score(fine) < cur.score(fine)-.01) break;
            }
            if (done() || elite.empty()) return;
            ++stale;
            if (!next.s.empty()) {
                if (next.score(fine) < cur.score(fine)) stale = 0;
                double slack = -std::log(1-random())*(fine ? .2 : .4);
                if (next.score(fine) <= cur.score(fine)+slack) cur = std::move(next);
            }
            if (!probes || stale >= 18) {
                cur = elite[pick(elite.size())];
                stale = 0;
            }
        }
    }

    // A lone exterior closing pair competes with the two dangles on
    // its child. Enumerate both dangles and the internal mismatches on
    // a cap, then splice in real child variants of matching polarity.
    struct Cover { int outer, inner; string l, r; };
    vector<Cover> covers;
    bool built_covers = false;
    void exterior() {
        if (kids(-1).size() != 1 || st.type != "single") return;
        int i = kids(-1)[0];
        if (kids(i).size() != 1 || dots[i+1].empty() || dots[i+1].size() > 4) return;
        int j = pt[i], v = kids(i)[0];
        if (!built_covers) {
            built_covers = true;
            int x = v-i-1, y = j-pt[v]-1;
            string t = string(i>0,'.')+"("+string(x,'.')+"(...)"+string(y,'.')+")"+string(j+1<p.n,'.');
            string drop = t;
            drop[i>0] = drop[t.size()-1-(j+1<p.n)] = '.';
            auto flank = [&](int pos) -> string {
                if (pos < 0 || pos >= p.n) return " ";
                if (p.locked[pos]) return string(1,p.begin_seq[pos]);
                return "AGUC";
            };
            auto opts = words(i);
            for (int w : domain[i]) for (int h : domain[v]) {
                if (!q.hi[w/2] || !q.hi[h/2]) continue;
                string cap = string(1,pairs[h][0])+"AAA"+pairs[h][1];
                for (auto& word : opts) {
                    if (done()) return;
                    for (char a : flank(i-1)) for (char b : flank(j+1)) {
                        string l = string(i>0,a)+pairs[w][0]+word.substr(0,x);
                        string r = word.substr(x)+pairs[w][1]+string(j+1<p.n,b);
                        string z = l+cap+r;
                        if (energy(z,t) <= energy(z,drop)+.001) covers.push_back({w,h,l,r});
                    }
                }
            }
        }
        std::shuffle(covers.begin(),covers.end(),rng);
        Record r;
        int probes = 0;
        for (auto& cover : covers) {
            for (auto& child : pools[v]) {
                if (done() || probes >= 96) return;
                if (child.end != cover.inner) continue;
                Counts c = child.count;
                ++c[cover.outer/2];
                if (q.pair_viol(c.data())) continue;
                string s(p.n,'A');
                for (int x : dots[0]) if (p.locked[x]) s[x] = p.begin_seq[x];
                s.replace(std::max(0,i-1),cover.l.size()+child.s.size()+cover.r.size(),
                          cover.l+child.s+cover.r);
                if (evaluate(s,r)) ++probes;
            }
        }
    }

    void construct() {
        progress("hg_grow");
        watson_crick = !q.lo[2] && !p.has_any_lock() && random() < .68;
        string initial = allocate();
        if (initial.empty()) return;
        Record r;
        evaluate(normalize(initial),r);
        for (auto it = g.pairs_0.rbegin(); it != g.pairs_0.rend() && !done(); ++it) {
            int i = it->first;
            auto fresh = grow(i,6);
            if (fresh.empty()) {
                // As in Growth.trial, a failed conditional beam need not
                // invalidate unrelated branches or the entire restart.
                string s = initial.substr(i,pt[i]-i+1);
                int w = 2*kind(initial,i);
                if (pairs[w][0] != s.front()) ++w;
                fresh.push_back({s,budget[i],energy(s,st.target.substr(i,s.size())),0,w});
            }
            pools[i] = std::move(fresh);
        }
        if (done()) return;
        exterior();
        auto trials = join(-1,240);
        std::sort(trials.begin(),trials.end(),by_rank);
        int count = 0;
        Record best;
        for (auto& f : trials) {
            if (done()) break;
            if (!evaluate(f.s,r)) continue;
            if (count == 0 || r.score() < best.score()) best = r;
            if (++count >= (p.n > 200 ? 4 : 64)) break;
        }
        if (count && !done()) {
            // Give this assembly its own escape path before going back
            // to the best full-strand records across all restarts.
            auto previous = std::move(elite);
            elite = {best};
            refine(best,60,false);
            if (!done()) refine(elite.front(),60,true);
            elite.insert(elite.end(),previous.begin(),previous.end());
            std::sort(elite.begin(),elite.end(),[](auto& a,auto& b){ return a.score() < b.score(); });
            if (elite.size() > 12) elite.resize(12);
        }
        watson_crick = false;
    }

public:
    Growth(const Puzzle& puzzle, const TargetGraph& graph, EngineHub& engines,
           double end, std::atomic<bool>& flag, int worker, int seed, SolveOutcome& result)
        : p(puzzle), g(graph), pt(g.pt0), st(p.states[0]), hub(engines), v1(p.folder == "Vienna"),
          q(u1::ExactQuota::build(p,g).qb), start(now_sec()), deadline(end), stop(flag), out(result),
          stream(uint64_t(seed)+uint64_t(worker)*1000003), rng(stream), owner(p.n,-1), parent(p.n,-1), mask(p.n),
          domain(p.n), dots(p.n+1), outside(p.n), pools(p.n), budget(p.n) {}

    void run(const vector<string>& seeds, bool polish_only) {
        if (done() || (polish_only && seeds.empty()) || !init_tree()) return;
        if (!seeds.empty()) progress("hg_reconcile");
        for (const string& seed : seeds) {
            if (done()) return;
            Record r;
            evaluate(normalize(seed),r);
        }
        if (done() || (polish_only && elite.empty())) return;
        double end = deadline;
        if (std::all_of(p.locked.begin(),p.locked.end(),[](bool x){return x;})) {
            Record r;
            if (!polish_only) evaluate(normalize(p.begin_seq),r);
            return;
        }
        if (!elite.empty()) {
            set_budget(elite.front().s);
            deadline = polish_only ? end : start + (end-start)*(p.n > 200 ? .55 : .22);
            while (!done()) {
                refine(elite.front(),90,false);
                if (!done()) refine(elite.front(),100,true);
            }
            deadline = end;
            if (polish_only || done()) return;
            // A near miss can dominate the elite list for an entire run.
            // Preserve its verdict in out, but restart growth on the same
            // random stream and with the same history as a cold invocation.
            elite.clear();
            rivals.clear();
            seen.clear();
            rng.seed(stream);
        }
        while (!done()) {
            deadline = now_sec()+.52*(end-now_sec());
            construct();
            deadline = end;
            if (done() || elite.empty()) return;
            refine(elite.front(),110,false);
            if (!done()) refine(elite.front(),160,true);
        }
    }
};

inline void solve_hairpin_grow(const Puzzle& pz, const TargetGraph& g, EngineHub& hub,
                               double deadline, std::atomic<bool>& stop_flag,
                               int worker_id, int seed, SolveOutcome& out,
                               const std::vector<std::string>& init_seqs = {},
                               bool polish_only = false) {
    if (!pz.valid || pz.states.size() != 1 || pz.states[0].has_pk || out.solved ||
        (pz.folder != "Vienna" && pz.folder != "Vienna2") || !hub.supports(pz)) return;
    const auto& st = pz.states[0];
    if (st.type != "single" && !(st.type == "aptamer" && st.fold_version >= 2)) return;
    if (pz.folder == "Vienna2" && st.uses_loop_site() && !hub.v2.site_available) return;
    Growth(pz,g,hub,deadline,stop_flag,worker_id,seed,out).run(init_seqs,polish_only);
}
} // namespace rnanvil::hairpin_grow
