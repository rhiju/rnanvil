// See docs/PORT_COUPLED_CP.md for the optional baseline injection.
#include "solver_cegar_lns.hpp"
#include <cassert>
#include <iostream>
#include <map>
using namespace rnanvil;
using namespace rnanvil::coupled_cp;

static void unit_tests() {
    auto p=build_puzzle("test","","Vienna","((...))","SHAPE,0","xoooooo","GGAAACC","");
    assert(p.valid);
    auto g=TargetGraph::build(p);
    std::atomic<bool> stop(false);
    IDs all{0,1,2,3,4};
    std::mt19937 rng(42);
    int feasible=0;
    for (int trial=0;trial<100;++trial) {
        p.con.max_consec[trial%4]=2+rng()%3;
        p.con.min_gu=rng()%2;
        p.con.max_gc=rng()%3;
        p.con.min_au=rng()%2;
        p.con.max_au=1+rng()%2;
        p.con.max_gu=1+rng()%2;
        p.con.min_gc=rng()%2;
        CoupledBlockCP cp(p,g,p.begin_seq,all);
        assert(cp.units[0].size==2);
        cp.lo[3+trial%4]=rng()%3;
        cp.hi[3+(trial+1)%4]=1+rng()%3;
        for (int j=0;j<3;++j) {
            auto& r=cp.add_cut(-5,1,j==0);
            for (auto& row:r.coef) for (int& v:row) v=int(rng()%20)-8;
        }
        long long optimum=LLONG_MIN;
        std::string s=p.begin_seq;
        auto brute=[&](auto&& self,int i,std::array<int,3> m)->void {
            if (i<int(cp.units.size())) {
                auto& u=cp.units[i];
                for (int v=0;v<u.size;++v) {
                    u.put(s,v);
                    auto next=m;
                    for (int r=0;r<3;++r) next[r]+=cp.cuts[r].coef[i][v];
                    self(self,i+1,next);
                }
                return;
            }
            if (m[0]<1 || !target_comp_ok(p,g,s)) return;
            for (int b=0;b<4;++b) {
                int n=std::count(s.begin(),s.end(),code_base(b));
                if (n<cp.lo[b+3] || n>cp.hi[b+3]) return;
            }
            long long score=*std::min_element(m.begin(),m.end());
            for (int v:m) score-=24*std::max(0,1-v);
            for (int k=0;k<p.n;++k) if (s[k]!=p.begin_seq[k]) score-=120;
            optimum=std::max(optimum,score);
        };
        brute(brute,0,{-5,-5,-5});
        cp.solve(now_sec()+2,stop);
        assert(!cp.truncated && cp.best.empty()==(optimum==LLONG_MIN));
        if (!cp.best.empty()) {
            ++feasible;
            assert(cp.best.front().score==optimum && cp.best.front().seq[0]=='G');
        }
    }
    auto q=build_puzzle("run","","Vienna",".....","SHAPE,0","","AACAA","");
    auto graph=TargetGraph::build(q);
    q.con.max_consec[0]=3;
    CoupledBlockCP run(q,graph,q.begin_seq,{2});
    run.solve(now_sec()+1,stop);
    assert(run.best.size()==3);
    for (auto& b:run.best) assert(b.seq[2]!='A');
    run.lo[3]=5;
    run.solve(now_sec()+1,stop);
    assert(run.best.empty() && run.nodes<=2);
    run.lo[3]=0;
    run.node_limit=1;
    run.solve(now_sec()+1,stop);
    assert(run.nodes==1 && run.truncated && run.best[0].seq==q.begin_seq);
    stop=true;
    run.solve(now_sec()+1,stop);
    assert(run.nodes==0 && run.best.empty());
    stop=false;
    run.solve(now_sec()-1,stop);
    assert(run.nodes==0 && run.best.empty());

    for (int length:{12,24,40,56}) {
        auto block=build_puzzle("block","","Vienna",std::string(length,'.'),"SHAPE,0",
                                "",std::string(length,'A'),"");
        IDs active;
        for (int i=0;i<length;++i) active.push_back(i);
        CoupledBlockCP cp(block,TargetGraph::build(block),block.begin_seq,active);
        cp.lo[5]=length;
        cp.solve(now_sec()+1,stop);
        assert(cp.nodes==2 && cp.best.size()==1 && cp.best[0].seq==std::string(length,'G'));
    }
    CoupledBlockCP breaker(q,graph,"ACCCU",{0});
    breaker.add_cut(-100).conditional.emplace_back(0,4);
    breaker.solve(now_sec()+1,stop);
    assert(breaker.best.size()==2);
    for (auto& b:breaker.best) assert(!is_canonical(b.seq[0],b.seq[4]));

    EternaFoldParams e;
    assert(e.load("engine_src/EternaFoldParams.v1",""));
    auto t=build_puzzle("ef","","EternaFold","((....))","SHAPE,0","","CUAAAAAG","");
    auto tg=TargetGraph::build(t);
    auto rival=pair_table("(......)");
    for (bool lf:{false,true}) {
        CoupledBlockCP cp(t,tg,t.begin_seq,{0,1,2});
        EFGap gap;
        gap.add(e,tg.pt0,1);
        gap.add(e,rival,-1);
        auto& r=cp.add_cut(0,-1000000);
        assert(gap.compile(cp,r,e,lf,now_sec()+2,stop));
        cp.cap=1000000; cp.edit_penalty=0; cp.keep=144;
        cp.solve(now_sec()+2,stop);
        assert(cp.best.size()==144);
        for (auto& b:cp.best) {
            auto& s=b.seq;
            double delta=e.target_score(s,tg.pt0)-e.target_score(s,rival);
            if (lf && s.substr(0,2)=="CU" && s.substr(6)=="AG")
                delta+=.4696145329-e.stack[1][2][3][0];
            assert(std::abs(1000*delta-b.score)<5);
        }
    }
    std::cout<<"100 exhaustive models ("<<feasible<<" feasible), 5 boundary checks, "
                "4 block sizes, 1 conditional cut, 288 EF/LF scores passed\n";
}

#ifdef WITH_BASELINE
static int benchmark(std::string dir,double seconds) {
    EngineHub hub;
    hub.init_default();
    hub.ef.contrafold_bin.clear(); // use the in-process Viterbi oracle for both arms
    std::map<std::string,int> near;
    for (auto& row:parse_csv_rfc4180(dir+"/omni_28k_results/omni_final_survivors.csv"))
        if (row.size()>8 && !row[8].empty() && std::isdigit(row[8][0])) near[row[0]]=std::stoi(row[8]);
    auto puzzles=load_puzzles_csv(dir+"/all_tried_puzzles.csv");
    for (auto& p:load_puzzles_csv(dir+"/survivors_nonnp.csv")) puzzles.push_back(p);
    std::stable_sort(puzzles.begin(),puzzles.end(),[](auto& a,auto& b){return a.n<b.n;});
    std::set<std::string> seen;
    int total=0;
    for (std::string folder:{"Vienna","Vienna2","EternaFold","LinearFoldE"}) {
        int count=0;
        for (auto& p:puzzles) {
            if (p.folder!=folder || !p.valid || p.states.size()!=1 || p.states[0].has_pk ||
                p.states[0].type!="single" || !hub.supports(p) || !seen.insert(p.id).second) continue;
            auto g=TargetGraph::build(p);
            bool quota=u1::ExactQuota::build(p,g).constrained;
            if (!quota && (!near.count(p.id) || near[p.id]>6)) continue;
            if ((folder=="EternaFold" || folder=="LinearFoldE") && !RivalSearch::ef_loops_fit(g.pt0)) continue;
            std::cout<<folder<<" "<<p.id<<" "<<p.n<<" "<<(quota?"quota":"near");
            for (int arm=0;arm<3;++arm) {
                auto solver=arm==0?(quota?baseline::solve_p99_cegar:baseline::solve_motif_cegar):
                            arm==1?(quota?cegar_lns::solve_p99_cegar:cegar_lns::solve_motif_cegar):
                            (folder=="EternaFold" || folder=="LinearFoldE")?
                                cegar_lns::solve_ef_cegar_sat:solve_lns_rival_cuts;
                SolveOutcome out;
                std::atomic<bool> stop(false);
                double start=now_sec();
                solver(p,g,hub,start+seconds,stop,0,17,out,{},false);
                double elapsed=now_sec()-start;
                if (out.solved) {
                    auto audit=hub.evaluate(p,out.seq);
                    if (!audit.solved || audit.bp || out.bp) return 1;
                }
                std::cout<<" "<<(out.seq.empty()?-1:out.bp)<<"/"<<out.solved<<"/"<<out.evals
                         <<"/"<<int(1000*elapsed);
            }
            std::cout<<std::endl;
            ++total;
            if (++count==(folder=="LinearFoldE"?4:folder=="EternaFold"?6:7)) break;
        }
    }
    std::cout<<total<<" puzzles, FP=0\n";
    return total==24?0:2;
}
#endif

int main(int argc,char** argv) {
    unit_tests();
#ifdef WITH_BASELINE
    if (argc>1) return benchmark(argv[1],argc>2?std::stod(argv[2]):.25);
#else
    (void)argc; (void)argv;
#endif
}
