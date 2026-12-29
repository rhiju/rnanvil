#pragma once
#include "solver_lfe.hpp"
#include <array>
#include <map>
#include <tuple>

namespace rnanvil::lfe_repair {
#ifdef RNANVIL_WASM_V2
inline bool supported(const Puzzle&, EngineHub&) { return false; }
inline void solve_lfe_repair_beam(const Puzzle&, const TargetGraph&, EngineHub&, double,
    std::atomic<bool>&, int, SolveOutcome&, const std::vector<std::string>& = {}) {}
inline void solve_lfe_surr_off(const Puzzle&, const TargetGraph&, EngineHub&, double,
    std::atomic<bool>&, int, SolveOutcome&, const std::vector<std::string>& = {}) {}
#else
inline bool supported(const Puzzle& p, EngineHub& hub) {
    return p.folder == "LinearFoldE" && p.states.size() == 1 && hub.supports(p);
}

namespace detail {
inline constexpr const char* pairs[] = {"GC","CG","AU","UA","GU","UG"};
using Counts = std::array<int,3>;

struct Budget {
    double end;
    std::atomic<bool>& stop;
    bool done() const { return stop.load(std::memory_order_relaxed) || now_sec() >= end; }
};

struct Layout {
    const Puzzle& p;
    const TargetGraph& g;
    const EternaFoldParams& ef;
    Budget time;

    bool allowed(int i, int k) const {
        int j = g.pt0[i];
        return (!p.locked[i] || p.begin_seq[i] == pairs[k][0]) &&
               (!p.locked[j] || p.begin_seq[j] == pairs[k][1]);
    }

    // Viterbi over a whole stem including its single-base interruptions.
    // A predecessor records both the oriented pair and the optimal bulge letter.
    bool pack(std::string& s, const std::vector<int>& arm, Counts quota, bool gc_tip) const {
        using Key = std::array<int,3>; // AU, GU, last pair
        struct Cell { double score; Key prev; int site; char letter; };
        std::vector<std::map<Key,Cell>> layers(arm.size()+1);
        layers[0][{}] = {};
        for (int z = 0; z < int(arm.size()); ++z) {
            if (time.done()) return false;
            int i = arm[z], j = g.pt0[i];
            for (const auto& [key, cell] : layers[z]) {
                if (time.done()) return false;
                for (int k = 0; k < 6; ++k) {
                    if (time.done()) return false;
                    if (!allowed(i,k)) continue;
                    if (gc_tip && z+1==int(arm.size()) && k>=2) continue;
                    int au = key[0]+(k/2 == 1), gu = key[1]+(k/2 == 2);
                    if (au > quota[1] || gu > quota[2] || z+1-au-gu > quota[0]) continue;
                    int a = base_code(pairs[k][0]), b = base_code(pairs[k][1]);
                    double score = cell.score + ef.bp[b][a];
                    int site = -1;
                    char letter = 'A';
                    if (!z) {
                        int l = i ? base_code(s[i-1]) : 4, r = j+1<p.n ? base_code(s[j+1]) : 4;
                        score += ef.v64_A[b][a][r][l];
                    } else {
                        int u = arm[z-1], v = g.pt0[u];
                        int x = base_code(pairs[key[2]][0]), y = base_code(pairs[key[2]][1]);
                        int left = i-u-1, right = v-j-1;
                        if (!left && !right) score += ef.stack[x][y][a][b];
                        else {
                            site = left ? u+1 : v-1;
                            double best = -1e100;
                            for (int t = 0; t < 4; ++t) {
                                if (time.done()) return false;
                                char c = "ACGU"[t];
                                if (p.locked[site] && c != s[site]) continue;
                                double val = ef.bul[t] + ef.sl[left][right]
                                    + ef.v64_B[x][y][left?t:a][right?t:b]
                                    + ef.v64_B[b][a][right?t:y][left?t:x];
                                if (val > best) { best = val; letter = c; }
                            }
                            score += best;
                        }
                    }
                    if (z+1 == int(arm.size()))
                        score += g.children[i+1].empty()
                            ? ef.v64_B[a][b][base_code(s[i+1])][base_code(s[j-1])] : ef.hc[b][a];
                    Key next{au,gu,k};
                    auto [it, fresh] = layers[z+1].try_emplace(next, Cell{score,key,site,letter});
                    if (!fresh && score > it->second.score) it->second = {score,key,site,letter};
                }
            }
        }
        if (layers.back().empty()) return false;
        auto winner = std::max_element(layers.back().begin(), layers.back().end(),
            [](const auto& a, const auto& b){ return a.second.score < b.second.score; });
        Key key = winner->first;
        for (int z = int(arm.size()); z > 0; --z) {
            if (time.done()) return false;
            auto& c = layers[z].at(key);
            int i = arm[z-1];
            s[i] = pairs[key[2]][0];
            s[g.pt0[i]] = pairs[key[2]][1];
            if (c.site >= 0) s[c.site] = c.letter;
            key = c.prev;
        }
        return true;
    }

    std::string seed(int phase) const {
        std::string s(p.n,'A');
        auto put = [&](int i, char c) { if (!p.locked[i] && g.pt0[i]<0) s[i]=c; };
        std::vector<std::vector<int>> arms;
        std::vector<int> group(p.n,-1), mask(p.n);
        Counts forced{}, possible{};
        for (int i=0; i<p.n; ++i) {
            if (time.done()) return {};
            if (p.locked[i]) s[i]=p.begin_seq[i];
        }
        for (auto [i,j] : g.pairs_0) {
            if (time.done()) return {};
            if (group[i]<0) { group[i]=int(arms.size()); arms.emplace_back(); }
            arms[group[i]].push_back(i);
            auto& kids = g.children[i+1];
            if (kids.size()==1) {
                int u=kids[0], v=g.pt0[u];
                if (u>i && v<j && u-i+j-v<=3) group[u]=group[i];
                else if (u>i+1 && v<j-1) { put(i+1,'G'); if (v<j-2) put(v+1,'G'); }
            } else if (!kids.empty()) {
                if (kids.front()==i+3) put(i+1,'G');
                for (int u : kids) {
                    if (time.done()) return {};
                    int v=g.pt0[u];
                    if (v+3<=j && g.pt0[v+1]<0 && g.pt0[v+2]<0 && g.pt0[v+3]>=0) put(v+1,'G');
                }
            }
            for (int k=0;k<6;++k) if (allowed(i,k)) mask[i] |= 1<<(k/2);
            if (!mask[i]) return {};
            for (int k=0;k<3;++k) {
                forced[k] += mask[i]==(1<<k);
                possible[k] += (mask[i]>>k)&1;
            }
        }
        auto qb = u1::ExactQuota::build(p,g).qb;
        Counts need{qb.hi[0],0,0};
        need[2]=std::max(qb.lo[2],qb.n_pairs-need[0]-qb.hi[1]);
        need[1]=qb.n_pairs-need[0]-need[2];
        // Spread weak pairs by depth, reserving exposed ends and triloops for GC.
        std::vector<std::tuple<int,int,int>> order;
        for (const auto& arm : arms) {
            if (time.done()) return {};
            int a=arm.front(), b=arm.back(), len=int(arm.size());
            int nl=b-a+1-len, nr=g.pt0[a]-g.pt0[b]+1-len;
            bool leaf=g.children[b+1].empty();
            if (leaf) {
                put(b+1,nl?'U':'G');
                if (nl) put(g.pt0[b]-1,'U');
            }
            for (int z=0;z<len;++z) {
                if (time.done()) return {};
                int i=arm[z], j=g.pt0[i];
                bool rev=nl+nr ? nr>nl : (!leaf || ((z+phase)%2));
                if (nl+nr && !z && len>2 && g.pair_to_stem[i]>=0 && !g.stems[g.pair_to_stem[i]].is_root)
                    rev=!rev;
                if (z && i-arm[z-1]==2) put(i-1,nl>=nr?'U':'A');
                if (z && g.pt0[arm[z-1]]-j==2) put(j+1,nr>nl?'U':'A');
                for (int k=0;k<6;++k) if (allowed(i,k^int(rev))) {
                    s[i]=pairs[k^int(rev)][0]; s[j]=pairs[k^int(rev)][1]; break;
                }
                order.emplace_back(j-i==4 ? p.n+1 : (!z ? p.n : z),leaf?-len:len,i);
            }
        }
        std::sort(order.begin(),order.end());
        std::vector<Counts> quotas(arms.size());
        std::vector<bool> gc_tip(arms.size());
        int weak=need[1]+need[2], wob=need[2];
        long long slot=phase;
        for (auto [depth,length,i] : order) {
            if (time.done()) return {};
            for (int k=0;k<3;++k) {
                forced[k]-=mask[i]==(1<<k);
                possible[k]-=(mask[i]>>k)&1;
            }
            bool gu=weak && (slot*wob)%weak<wob;
            int chosen=-1;
            // With three kinds, singleton and complementary capacity tests
            // cover every nontrivial subset of kinds (Hall's condition).
            for (int k : {gu?2:1,gu?1:2,0}) {
                if (!(mask[i]&(1<<k))) continue;
                bool ok=true;
                for (int t=0;t<3;++t) {
                    int rem=need[t]-(k==t);
                    if (rem<forced[t] || rem>possible[t]) ok=false;
                }
                if (ok) { chosen=k; break; }
            }
            if (chosen<0) return {};
            if (chosen) ++slot;
            --need[chosen];
            ++quotas[group[i]][chosen];
            if (g.pt0[i]-i==4 && !chosen) gc_tip[group[i]]=true;
        }
        for (size_t a=0;a<arms.size();++a) {
            if (time.done()) return {};
            if ((phase || quotas[a][1] || quotas[a][2]) && !pack(s,arms[a],quotas[a],gc_tip[a])) return {};
        }
        return s;
    }
};

struct Candidate {
    std::string seq;
    std::vector<int> pred;
    int violations, bp;
    double gap;
    bool operator<(const Candidate& c) const {
        return std::tie(violations,bp,gap,seq)<std::tie(c.violations,c.bp,c.gap,c.seq);
    }
};

struct Search {
    const Puzzle& p;
    const TargetGraph& g;
    EngineHub& hub;
    Budget time;
    std::mt19937_64& rng;
    SolveOutcome& out;
    u1::ExactQuota quota = u1::ExactQuota::build(p,g);
    std::set<std::string> seen{};
    std::vector<Candidate> elite{};

    bool evaluate(std::string s, const char* stage, std::vector<Candidate>& pool) {
        if (time.done() || int(s.size())!=p.n || s.find_first_not_of("ACGU")!=s.npos) return false;
        for (int i=0;i<p.n;++i) {
            if (time.done() || (p.locked[i] && s[i]!=p.begin_seq[i])) return false;
        }
        if (seen.size()>8192) seen.clear();
        if (!seen.insert(s).second || time.done()) return false;
        auto er=hub.evaluate(p,s);
        ++out.evals;
        if (er.preds.empty() || int(er.preds[0].size())!=p.n) return false;
        Candidate c{s,pair_table(er.preds[0]),quota.total_viol(p,g,s),er.bp,er.gap};
        bool solved=er.solved && er.bp==0;
        if (solved || elite.empty() || c<elite.front()) {
            out.seq=s;
            out.bp=er.bp;
            out.gap=er.gap;
            out.reasons=er.reasons;
            out.stage=stage;
            out.solved=solved;
            if (solved) { time.stop.store(true); return true; }
        }
        elite.push_back(c);
        std::sort(elite.begin(),elite.end());
        if (elite.size()>6) elite.pop_back();
        pool.push_back(std::move(c));
        return true;
    }

    std::vector<std::string> moves(const Candidate& c) {
        const auto& pt=g.pt0;
        std::vector<int> defects;
        for (int i=0;i<p.n;++i) {
            if (time.done()) return {};
            if (pt[i]!=c.pred[i] || !consec_ok_at(c.seq,i,p.con.max_consec) ||
                (pt[i]>=0 && !is_canonical(c.seq[i],c.seq[pt[i]]))) defects.push_back(i);
        }
        if (defects.empty()) defects=g.closing_lefts;
        std::shuffle(defects.begin(),defects.end(),rng);
        std::vector<std::string> result;
        auto push=[&](const std::string& s) {
            if (!time.done() && s!=c.seq && !seen.count(s) && quota.total_viol(p,g,s)<=c.violations)
                result.push_back(s);
        };
        Layout layout{p,g,hub.ef,time};
        for (int d : defects) {
            if (time.done() || result.size()>=48) break;
            int i=pt[d]<0 ? d : std::min(d,pt[d]), j=pt[i];
            if (j<0) {
                for (char b : std::string("ACGU")) {
                    if (p.locked[i] || time.done()) break;
                    if (c.pred[i]>=0 && is_canonical(b,c.seq[c.pred[i]])) continue;
                    auto s=c.seq;
                    s[i]=b;
                    push(s);
                }
                continue;
            }
            auto flip=[&](int a,int k) {
                if (!layout.allowed(a,k) || time.done()) return;
                int b=pt[a], kind=lfe_omni::pair_kind(c.seq[a],c.seq[b]);
                auto s=c.seq;
                s[a]=pairs[k][0]; s[b]=pairs[k][1];
                if (s==c.seq) return;
                push(s);
                if (kind<0 || kind==k/2 || !quota.qb.has_pair_bounds) return;
                // Exchange kinds with a compatible donor, including half-locked pairs.
                size_t start=rng()%g.pairs_0.size();
                int donors=0;
                for (size_t z=0;z<g.pairs_0.size() && donors<2;++z) {
                    if (time.done()) return;
                    auto [u,v]=g.pairs_0[(start+z)%g.pairs_0.size()];
                    if (u==a || lfe_omni::pair_kind(c.seq[u],c.seq[v])!=k/2) continue;
                    for (int t : {2*kind,2*kind+1}) if (layout.allowed(u,t)) {
                        auto swap=s;
                        swap[u]=pairs[t][0]; swap[v]=pairs[t][1];
                        push(swap);
                        ++donors;
                    }
                }
            };
            for (int k=0;k<6 && !time.done();++k) flip(i,k);
            int sid=g.pair_to_stem[i];
            if (sid>=0) {
                const auto& stem=g.stems[sid].pairs;
                for (int a : {stem.front().first,stem.back().first}) {
                    if (time.done()) break;
                    if (a!=i) { flip(a,0); flip(a,1); }
                    int b=pt[a];
                    for (int u : {a-1,a+1,b-1,b+1}) {
                        if (time.done()) break;
                        if (u<0 || u>=p.n || pt[u]>=0 || p.locked[u]) continue;
                        for (char base : std::string("GAUC")) {
                            if (time.done()) break;
                            auto s=c.seq;
                            s[u]=base;
                            push(s);
                        }
                    }
                }
            }
        }
        std::shuffle(result.begin(),result.end(),rng);
        return result;
    }

    void domains(std::string s, double until, std::vector<Candidate>& pool) {
        std::vector<std::pair<int,int>> windows;
        int end=-1;
        for (auto [i,j] : g.pairs_0) {
            if (time.done() || now_sec()>=until) return;
            if (i>end && j-i+1>=35 && j-i+1<=240 && j-i+1<p.n) {
                windows.emplace_back(i,j-i+1);
                end=j;
            }
        }
        int left=int(windows.size());
        bool changed=false;
        for (auto [i,len] : windows) {
            if (time.done() || now_sec()>=until) break;
            double start=now_sec(), limit=start+(until-start)/left--;
            Puzzle sub=build_puzzle(p.id,"",p.folder,p.states[0].target.substr(i,len),
                                    "SHAPE,0",p.locks.substr(i,len),p.begin_seq.substr(i,len),"");
            if (!sub.valid) continue;
            auto graph=TargetGraph::build(sub);
            // Reserve the counts already spent outside the window.
            Counts outside{}, inside{};
            count_pairs(s,g.pt0,outside[0],outside[1],outside[2]);
            count_pairs(s.substr(i,len),graph.pt0,inside[0],inside[1],inside[2]);
            sub.con=p.con;
            for (int t=0;t<3;++t) outside[t]-=inside[t];
            sub.con.max_gc=quota.qb.hi[0]-outside[0];
            sub.con.max_au=quota.qb.hi[1]-outside[1];
            sub.con.max_gu=quota.qb.hi[2]-outside[2];
            sub.con.min_gc=std::max(0,quota.qb.lo[0]-outside[0]);
            sub.con.min_au=std::max(0,quota.qb.lo[1]-outside[1]);
            sub.con.min_gu=std::max(0,quota.qb.lo[2]-outside[2]);
            sub.con.min_pairs=0;
            sub.con.max_pairs=-1;
            SolveOutcome local;
            Search child{sub,graph,hub,{limit,time.stop},rng,local};
            // Local success must never set the caller's global stop flag.
            std::vector<Candidate> trials;
            auto fold=[&](const std::string& seq) {
                if (child.time.done() || !child.seen.insert(seq).second) return;
                auto er=hub.evaluate(sub,seq);
                ++out.evals;
                trials.push_back({seq,pair_table(er.preds[0]),child.quota.total_viol(sub,graph,seq),er.bp,er.gap});
            };
            fold(s.substr(i,len));
            if (trials.empty()) continue;
            Candidate cur=trials.front();
            for (int round=0;round<6 && cur.bp && !child.time.done();++round) {
                trials.clear();
                for (auto& move : child.moves(cur)) {
                    if (child.time.done() || trials.size()>=6) break;
                    fold(move);
                }
                if (trials.empty()) break;
                auto& next=*std::min_element(trials.begin(),trials.end());
                if (next<cur) cur=next;
            }
            auto full=s;
            full.replace(i,len,cur.seq);
            if (full!=s && quota.total_viol(p,g,full)<=quota.total_viol(p,g,s)) {
                s=std::move(full);
                changed=true;
            }
        }
        if (changed) evaluate(s,"lfe_domains",pool);
    }

    void expand_beam(bool single_pass) {
        std::vector<Candidate> pool;
        int width=p.n<=1400?6:5;
        auto beam=elite;
        for (int depth=0;!time.done();++depth) {
            if (depth>0 && depth%(elite.front().bp<=8?5:4)==0) {
                if (single_pass) break;
                beam=elite;
            }
            pool.clear();
            for (auto& parent : beam) {
                if (time.done()) break;
                int evaluated=0;
                for (auto& s : moves(parent)) {
                    if (time.done() || evaluated>=8) break;
                    evaluated+=evaluate(s,"lfe_beam",pool);
                }
            }
            if (pool.empty()) break;
            std::sort(pool.begin(),pool.end());
            if (int(pool.size())>width) pool.resize(width);
            beam=pool;
        }
    }

    void run(const std::vector<std::string>& init, bool sa) {
        std::vector<Candidate> pool;
        if (!out.seq.empty()) evaluate(out.seq,"lfe_resume",pool);
        for (auto& s : init) {
            if (time.done()) return;
            evaluate(s,"lfe_init",pool);
        }
        double start=now_sec(), remaining=time.end-start;
        Layout layout{p,g,hub.ef,{start+remaining*.2,time.stop}};
        for (int phase=0;phase<4 && !layout.time.done();++phase)
            evaluate(layout.seed(phase),"lfe_layout",pool);
        if (time.done()) return;
        if (elite.empty()) evaluate(make_quota_opening(p,g,rng,0,hub.ef.loaded?hub.ef.stack_table:nullptr),
                                    "lfe_open",pool);
        if (time.done() || elite.empty()) return;
        if (!p.states[0].has_pk && p.n>=70) {
            double t=now_sec();
            domains(elite.front().seq,t+std::min(12.,(time.end-t)*.25),pool);
        }
        const double finish=time.end;
        if (sa) time.end=now_sec()+.4*(finish-now_sec());
        expand_beam(sa);
        time.end=finish;
        if (!sa || time.done()) return;
        Candidate cur=elite.front();
        int stale=0, exhausted=0;
        while (!time.done()) {
            pool.clear();
            for (auto& s : moves(cur)) {
                if (time.done() || pool.size()>=8) break;
                evaluate(s,"lfe_sa",pool);
            }
            if (pool.empty()) {
                if (++exhausted > int(elite.size())) {
                    // Retry from the elite with a fresh donor sample and wider expansion.
                    expand_beam(false);
                    break;
                }
                cur=elite[exhausted % elite.size()];
                continue;
            }
            exhausted=0;
            auto& next=*std::min_element(pool.begin(),pool.end());
            int delta=next.bp-cur.bp;
            double temp=.55+.45*std::min(6,stale);
            double prob=std::exp(-.6*(std::max(0,delta)+std::max(0.,next.gap-cur.gap))/temp);
            if (next<cur) { cur=next; stale=0; }
            else {
                if (next.violations==cur.violations && delta<=4 &&
                    std::generate_canonical<double,53>(rng)<prob) cur=next;
                if (++stale>=(p.n<=600?24:18)) { cur=elite[rng()%elite.size()]; stale=0; }
            }
        }
    }
};
} // namespace detail

inline void solve_lfe_repair_beam(const Puzzle& p, const TargetGraph& g, EngineHub& hub,
        double deadline, std::atomic<bool>& stop, int seed, SolveOutcome& best,
        const std::vector<std::string>& init = {}) {
    if (stop.load() || now_sec()>=deadline || best.solved || !supported(p,hub)) return;
    std::mt19937_64 rng(seed);
    detail::Search{p,g,hub,{deadline,stop},rng,best}.run(init,false);
}

inline void solve_lfe_surr_off(const Puzzle& p, const TargetGraph& g, EngineHub& hub,
        double deadline, std::atomic<bool>& stop, int seed, SolveOutcome& best,
        const std::vector<std::string>& init = {}) {
    if (stop.load() || now_sec()>=deadline || best.solved || !supported(p,hub)) return;
    std::mt19937_64 rng(seed);
    detail::Search{p,g,hub,{deadline,stop},rng,best}.run(init,true);
}
#endif
} // namespace rnanvil::lfe_repair
