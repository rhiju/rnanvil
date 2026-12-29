// Build with -Isrc. For the baseline prepend the four v1.3 headers to
// this translation unit and define BASELINE_V13 (see report).
#ifndef BASELINE_V13
#include "solver_donor_relay.hpp"
#include "solver_p94_p100a.hpp"
#include "solver_motif_clamp.hpp"
#include "solver_boltz_v2.hpp"
#include "solver_switch_polish.hpp"
#endif
#include <cassert>
#include <iostream>

using namespace rnanvil;
using namespace std;

int main(int argc,char** argv) {
    bool small=argc>1 && string(argv[1])=="small";
    EngineHub h;
    h.init_default();
    assert(h.v1.available && h.v2.available && h.v2.site_available);
    cout<<"PF available "<<h.v2.has_partition()<<endl;
    map<string,Puzzle> data;
    if (!small) for (auto& p:load_puzzles_csv(argc>1?argv[1]:
        "all_tried_puzzles.csv")) data.emplace(p.id,std::move(p));
    for (auto& p:load_puzzles_csv("examples/sample_puzzles.csv")) data[p.id]=p;
    int solved=0,total=0;
    auto run=[&](string lane,Puzzle p,vector<string> seeds=vector<string>{}) {
        assert(p.valid && h.supports(p));
        auto g=TargetGraph::build(p);
        atomic<bool> stop{false};
        SolveOutcome out;
        int seed=17;
        double end=now_sec()+.30;
        if (lane=="gc") p94_100a::solve_au_lowgc(p,g,h,end,stop,0,seed,out);
        if (lane=="clamp") motif_clamp::solve_motif_clamp(p,g,h,end,stop,0,seed,out);
        if (lane=="switch") sw_polish::solve_switch_polish(p,g,h,end,stop,0,seed,out);
        if (lane=="apt") boltz_v2::solve_boltz_v2(p,g,h,end,stop,0,seed,out,seeds,!seeds.empty());
#ifndef BASELINE_V13
        if (lane=="off") {
            boltz_v2::Search search(p,g,h,end,stop,out,seed);
            search.use_pf=false;
            search.run(seeds,false);
        }
        if (lane=="relay") donor_relay::solve_donor_relay(p,g,h,end,stop,seed,out,seeds);
#else
        if (lane=="relay") p97::solve_p97(p,g,h,end,stop,0,seed,out,seeds,true);
        // No PF-off implementation in v1.3.
#endif
        ++total;
        cout<<lane<<" "<<p.id<<" n="<<p.n<<" states="<<p.states.size()<<" gc="<<p.con.max_gc
            <<" evals="<<out.evals<<" bp="<<(out.seq.empty()?-1:out.bp)<<" solved="<<out.solved<<endl;
#ifndef BASELINE_V13
        assert(out.evals>0 && !out.seq.empty());
#endif
        if (!out.seq.empty()) {
            auto e=h.evaluate(p,out.seq);
            assert(e.bp==out.bp && e.solved==out.solved);
            assert(e.state_gaps.size()==p.states.size() && e.e_preds.size()==p.states.size());
            if (out.solved) {
                assert(!e.bp);
                ++solved;
                if (getenv("SHOW_SOLVED")) cout<<"verified "<<lane<<" "<<p.id<<" "<<p.con.max_gc<<" "<<p.structure<<" "<<out.seq<<endl;
            }
        }
    };
    auto hairpin=build_puzzle("fixture","","Vienna","..((((....))))....","SHAPE,0,GC,2","","","");
#ifndef BASELINE_V13
    assert(p94_100a::lowgc_eligible(hairpin));
    auto bound=hairpin;
    bound.con.max_gc=3;
    assert(!p94_100a::lowgc_eligible(bound));
    bound.con.max_gc=-1;
    assert(!p94_100a::lowgc_eligible(bound));
    bound.n=300;
    bound.con.max_gc=40;
    assert(p94_100a::lowgc_eligible(bound));
    bound.con.max_gc=41;
    assert(!p94_100a::lowgc_eligible(bound));

    // Force a locked handoff even when the ordinary cold start is perfect.
    // The first helix is already folded, the second is a weak AU helix.
    auto locked=build_puzzle("locked","","Vienna","((((....))))"+string(100,'.')+"(((....)))",
                             "SHAPE,0","","","");
    auto graph=TargetGraph::build(locked);
    string start="GGGGAAAACCCC"+string(100,'A')+"AAAAAAAUUU";
    locked.locked[116]=true;
    locked.locks[116]='x';
    atomic<bool> cancel{false};
    SolveOutcome local;
    motif_clamp::Designer d(locked,graph,h,now_sec()+1.,cancel,local,17);
    d.judge(start,"test");
    assert(!d.x.elite.empty());
    auto state=d.x.elite.front();
    assert(state.pred_pt[0]==11 && state.pred_pt[112]!=121);
    d.window(state,112,0);
    assert(local.evals>1 && local.seq.substr(0,12)==start.substr(0,12) && local.seq[116]=='A');
    assert(h.evaluate(locked,local.seq).solved==local.solved);
#endif
    run("gc",hairpin);
    run("clamp",build_puzzle("window","","Vienna",string(109,'.')+"((((....))))","SHAPE,0","","",""));
    auto sw=hairpin;
    sw.states.resize(17,hairpin.states.front());
    for (int i=1;i<17;++i) sw.con.shape_states.push_back(i);
    run("switch",sw);
    for (auto id:{"16663785","9679831"}) {
        auto p=data.at(id);
        p.states.resize(1);
        p.con.shape_states={0};
        assert(p.states.front().uses_loop_site());
        run("apt",p);
        if (p.id=="16663785") {
            auto g=TargetGraph::build(p);
            string rich(p.n,'A');
            for (auto [i,j]:g.pairs_0) {rich[i]='G'; rich[j]='C';}
            p.con.max_gc=2;
            assert(!h.evaluate(p,rich).solved);
            run("apt",p,{rich});
        }
    }
    run("off",data.at("7558174"));
    for (auto s:{"..((((....))))....","..(((....)))......"}) {
        auto p=build_puzzle("near","","Vienna",s,"SHAPE,0","","","");
        auto g=TargetGraph::build(p);
        string seq(p.n,'A');
        for (auto [i,j]:g.pairs_0) seq[j]='U';
        auto e=h.evaluate(p,seq);
        cout<<"initial bp="<<e.bp<<endl;
        assert(e.bp>0 && e.bp<=6);
        run("relay",p,{seq});
    }
    {
        auto p=data.at("7558174");
        auto g=TargetGraph::build(p);
        mt19937_64 rng(17);
        string near;
        for (int t=0;t<128;++t) {
            auto s=make_quota_opening(p,g,rng,t%8);
            if (s.empty()) continue;
            auto e=h.evaluate(p,s);
            if (e.bp>0 && e.bp<=6) {
                cout<<"initial bp="<<e.bp<<endl;
                near=s;
                break;
            }
        }
        assert(!near.empty());
        run("relay",p,{near});
    }
    if (!small) {
        for (auto id:{"6166391","2447780","2608171","8601956"}) run("gc",data.at(id));
        auto p=data.at("8601956");
        p.con.max_gc=40;
        run("gc",p);
        for (auto id:{"5031820","3029524","3154838"}) run("clamp",data.at(id));
        for (auto id:{"4364115","4390454","11326443"}) run("switch",data.at(id));
        run("off",data.at("8970444"));
    }
    cout<<"solved "<<solved<<"/"<<total<<" FP=0"<<endl;
}
