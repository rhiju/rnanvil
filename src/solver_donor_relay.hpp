#pragma once
#include "solver_cegar_lns.hpp"
#include "solver_inv_c.hpp"
#include "solver_p100b.hpp"
#include "solver_p97.hpp"

namespace rnanvil::donor_relay {
namespace detail {
using namespace vquota;

struct Relay : Context {
    using Context::Context;
    struct Candidate {
        Point x;
        int penalty;
        auto rank() const { return std::tie(x.bp,x.gap,penalty,x.s); }
    };
    vector<Candidate> pool;
    std::unordered_set<string> probed;

    void offer(string s) {
        if (done() || s.size()!=size_t(p.n) || !canonical(s)) return;
        int penalty=quota.total_viol(p,g,s);
        auto x=fold(s,"donor_probe",penalty!=0);
        if (x.s.empty()) return;
        pool.push_back({std::move(x),penalty});
        std::sort(pool.begin(),pool.end(),[](const Candidate& a,const Candidate& b) {
            return a.rank()<b.rank();
        });
        if (pool.size()>12) pool.pop_back();
    }

    void wave(Point base,double until) {
        probed.insert(base.s);
        int limit=out.evals+450;
        auto expired=[&]{return done() || now_sec()>=until || out.evals>=limit;};
        auto hot=neighborhood(base,2);
        vector<int> sources;
        for (int i:pairs) if (base.pt[i]==g.pt0[i]) sources.push_back(i);
        std::stable_sort(sources.begin(),sources.end(),[&](int i,int j){return donor[i]>donor[j];});
        for (int i:pairs) if (base.pt[i]!=g.pt0[i]) {
            int old=code(base.s,i);
            for (int c:domain[i]) if (c!=old) {
                if (expired()) return;
                string t=base.s;
                put(t,i,c);
                offer(t);
                if (old/2==c/2) continue;
                for (int j:sources) if (code(base.s,j)/2==c/2) {
                    if (expired()) return;
                    for (int replacement:{old,old^1}) if (put(t,j,replacement)) offer(t);
                    put(t,j,code(base.s,j));
                }
            }
        }
        for (int i:units) if (hot[i]) for (int c:domain[i]) {
            if (expired()) return;
            string t=base.s;
            put(t,i,c);
            offer(t);
        }
    }

    void run(vector<string> seeds) {
        if (!out.seq.empty()) seeds.insert(seeds.begin(),out.seq);
        if (seeds.empty()) seeds.push_back(p.begin_seq);
        for (auto& s:seeds) if (!done() && prepare(s)) offer(s);
        if (pool.empty() && !done()) offer(opening(0));
        const auto warm=std::array{inv_de::solve_solver_d_full,inv_c::solve_solver_c_full,
                                   p97::solve_p97,p100b::solve_p100b};
        for (int round=0;!done() && !pool.empty();++round) {
            auto it=std::find_if(pool.begin(),pool.end(),[&](const Candidate& c){
                return !probed.count(c.x.s);
            });
            double now=now_sec();
            if (it!=pool.end()) wave(it->x,now+std::min(.25,(end-now)*.35));
            else if (!out.seq.empty()) {
                // Diversify a stalled wave, keeping the incumbent for warm repair.
                auto s=opening(rng()%8);
                if (prepare(s)) offer(s);
            }
            vector<string> starts;
            if (!out.seq.empty()) starts.push_back(out.seq);
            for (const auto& c:pool) {
                if (done() || starts.size()>=4) break;
                string s=c.x.s;
                if ((!c.penalty || prepare(s)) && std::find(starts.begin(),starts.end(),s)==starts.end())
                    starts.push_back(s);
            }
            if (starts.empty() || done()) return;
            auto handoff=[&](auto solver,double seconds) {
                if (done()) return;
                SolveOutcome result;
                solver(p,g,hub,std::min(end,now_sec()+seconds),stop,0,int(rng()&0x7fffffff),
                       result,starts,true);
                out.evals+=result.evals;
                if (result.seq.empty()) return;
                if (result.solved) {
                    auto ev=hub.evaluate(p,result.seq);
                    ++out.evals;
                    if (ev.solved && !ev.bp) {
                        result.evals=out.evals;
                        out=std::move(result);
                        stop.store(true);
                    }
                } else {
                    if (done() && (out.seq.empty() ||
                        std::tie(result.bp,result.gap)<std::tie(out.bp,out.gap))) {
                        result.evals=out.evals;
                        out=std::move(result);
                        return;
                    }
                    offer(result.seq);
                    starts.insert(starts.begin(),result.seq);
                }
            };
            if (out.bp<=6 && !p.states[0].uses_old_site()) {
                // Reuse CEGAR's motif index and quota context. U1 has its
                // own clock origin and its proposals still require a hub fold.
                cegar_lns::Search local(p,g,hub,end,stop,out,rng());
                u1::PolisherState cur;
                if (!done() && local.ctx.fold_eval(starts.front(),cur,"donor_u1")) {
                    auto improved=cur;
                    double slice=std::min(.15,(end-now_sec())*.4);
                    u1::polish_near_miss_u1(local.ctx,cur,improved,u1::now_sec_u1()+slice,2,false);
                    if (improved.seq!=starts.front()) {
                        offer(improved.seq);
                        starts.insert(starts.begin(),improved.seq);
                    }
                }
            }
            handoff(warm[round%warm.size()],std::min(.3,(end-now_sec())*.5));
        }
    }
};
} // namespace detail

inline void solve_donor_relay(const Puzzle& pz,const TargetGraph& g,EngineHub& hub,
                              double deadline,std::atomic<bool>& stop_flag,int seed,
                              SolveOutcome& best,const std::vector<std::string>& init_seqs={}) {
    if (best.solved || stop_flag.load() || now_sec()>=deadline ||
        !vquota::supported(pz,hub) || pz.con.req_pseudoknot ||
        (pz.folder=="Vienna2" && pz.states[0].uses_loop_site() && !hub.v2.site_available)) return;
    detail::Relay(pz,g,hub,deadline,stop_flag,0,seed,best).run(init_seqs);
}
} // namespace rnanvil::donor_relay
