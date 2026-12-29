#include "solver_rescue.hpp"
#include "solver_p97.hpp"
#include "solver_p100b.hpp"
#include "solver_f.hpp"
#include <fstream>
#include <sstream>
#include <iostream>
#include <iomanip>

// Small deterministic checks for invariants the survivor CSV does not cover.
static int self_test() {
    using namespace rnanvil;
    using namespace vquota;
    EngineHub hub;
    hub.init_default();
    for (string folder:{"Vienna","Vienna2"}) {
        string shape="(((...((((((....))))))....)))";
        string locks(shape.size(),'o'), start(shape.size(),'A');
        locks[0]='x';
        start[0]='G';
        auto p=build_puzzle("test","",folder,shape,
            "SHAPE,0,GC,4,GCMIN,4,GU,2,GUMAX,2,AU,3,CONSECUTIVE_G,3,CONSECUTIVE_A,4",
            locks,start,"");
        if (!supported(p,hub)) return 3;
        auto g=TargetGraph::build(p);
        std::atomic<bool> stop(false);
        SolveOutcome out;
        solver_f::Solver f(p,g,hub,now_sec()+5,stop,0,17,out);
        f.topology();
        string s;
        for (int t=0;t<12 && s.empty();++t) s=f.smart(t);
        if (!f.legal(s) || f.counts(s)!=Counts{4,3,2}) return 4;

        // Force an outer defect with a perfectly folded 16-base child.
        Point x{s,shape,g.pt0};
        x.pt[2]=x.pt[g.pt0[2]]=-1;
        auto c=f.extract(x,2);
        if (c.seq.size()>65 || c.seq.find("GUCGAAAGAC")==string::npos ||
            c.st.find("(((....)))")==string::npos || std::count(c.map.begin(),c.map.end(),-1)!=10)
            return 5;
        auto sub=f.redesign(c,0,0,f.end);
        if (sub.empty() || !out.evals) return 6;
        for (size_t i=0;i<c.map.size();++i)
            if ((c.map[i]<0 || p.locked[c.map[i]]) && sub[i]!=c.seq[i]) return 7;
        p.states[0].site_raw={6,7,20,21};
        if (!f.extract(x,2).seq.empty()) return 8;
        p.states[0].site_raw.clear();

        // A trial over budget must stay private. A protected edit must be
        // retained even when restoring the exact original histogram.
        string y=s;
        int i=f.quota.free_pl.front();
        int k=f.code(s,i)/2;
        f.put(y,i,2*((k+1)%3));
        if (!f.slack(y)) return 9;
        f.fold(y,"sf_tunnel",true);
        if (!out.seq.empty() || stop.load()) return 10;
        Mask m(p.n);
        m[i]=1;
        Counts exact=f.counts(s);
        int edit=f.code(y,i);
        if (!f.project(y,m,&exact) || !f.legal(y) || f.code(y,i)!=edit) return 11;

        // Compare the cached marginal against full state energies.
        p97::Designer d(p,g,hub,f.end,stop,0,17,out);
        d.deletions();
        for (auto& r:d.bank) for (auto seq:{s,y,s}) {
            double diff=d.diff(seq,d.energy(seq,d.target),r);
            double ref=hub.state_energy(p,seq,0,shape)-hub.state_energy(p,seq,0,r.st);
            if (std::abs(diff-ref)>1e-5) return 12;
        }
        std::cout << folder << " quota, cap, protection and energy checks passed\n";
    }
    return 0;
}

// One process per (puzzle, method). Output TSV includes the full witness so
// every claim can be checked again in a fresh engine instance.
int main(int argc, char** argv) {
    using namespace rnanvil;
    if (argc==2 && std::string(argv[1])=="--self-test") return self_test();
    if (argc < 5) {
        std::cerr << "usage: bench_vquota csv seeds.tsv method id [seconds seed | sequence for eval]\n";
        return 2;
    }
    std::string method = argv[3], id = argv[4];
    std::ifstream input(argv[2]);
    if (!input) return 2;
    std::vector<std::string> seeds;
    for (std::string row; std::getline(input,row);) {
        std::istringstream line(row);
        std::string key, field;
        line >> key;
        if (key != id) continue;
        for (int i=0;i<4;++i) line >> field;
        if (line >> field) seeds.push_back(field);
    }
    EngineHub hub;
    hub.init_default();
    for (auto& p : load_puzzles_csv(argv[1])) if (p.id==id) {
        if (!p.valid || !hub.supports(p)) return 3;
        auto g = TargetGraph::build(p);
        if (method=="eval" || method=="--eval-only") {
            if (argc!=6 || std::string(argv[5]).size()!=size_t(p.n)) return 2;
            auto e=hub.evaluate(p,argv[5],true);
            std::cout << e.bp << '\t' << (e.solved && e.bp==0) << '\n';
            return 0;
        }
        int before = seeds.empty() ? -1 : hub.evaluate(p,seeds.front(),true).bp;
        int seed = argc>6 ? std::stoi(argv[6]) : 17;
        SolveOutcome out;
        std::atomic<bool> stop(false);
        double start=now_sec(), end=start+(argc>5 ? std::stod(argv[5]) : 15.);
        if (method=="p97") p97::solve_p97(p,g,hub,end,stop,0,seed,out,seeds);
        else if (method=="p100b") p100b::solve_p100b(p,g,hub,end,stop,0,seed,out,seeds);
        else if (method=="solver_f") solver_f::solve_solver_f(p,g,hub,end,stop,0,seed,out,seeds);
        else if (method=="P97" || method=="P100b" || method=="Subtree")
            rescue::solve_rescue(p,g,hub,end,stop,0,seed,out,seeds,false,
                method=="P97" ? rescue::P97 : method=="P100b" ? rescue::P100b : rescue::Subtree);
        else return 2;
        double elapsed=now_sec()-start;
        EvalResult check;
        if (!out.seq.empty()) check=hub.evaluate(p,out.seq,true);
        bool verified=check.solved && check.bp==0;
        std::cout << id << '\t' << p.n << '\t' << method << '\t' << before << '\t'
                  << (out.seq.empty() ? -1 : check.bp) << '\t' << out.solved << '\t'
                  << verified << '\t' << std::fixed << std::setprecision(3) << elapsed
                  << '\t' << out.evals << '\t' << out.stage << '\t' << out.seq << '\n';
        return out.solved && !verified ? 1 : 0;
    }
    return 2;
}
