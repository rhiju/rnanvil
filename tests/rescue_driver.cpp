// Isolate one method from the portfolio for differential tests.
#include "solver_omni.hpp"
#include <iostream>
using namespace rnanvil;
int main(int argc,char** argv) {
    if (argc!=7) return 2;
    EngineHub hub;
    hub.init_default();
    for (auto& p:load_puzzles_csv(argv[1])) if (p.id==argv[2]) {
        auto g=TargetGraph::build(p);
        std::string seq=argv[4];
        std::atomic<bool> stop(false);
        SolveOutcome out;
        if (std::string(argv[3])=="perturb") {
            rescue::Search search{rescue::Fast,p,g,hub,0,0,stop,std::mt19937_64(0),out,u1::ExactQuota::build(p,g)};
            for (int i=0;i<p.n;++i) for (int c=0;c<6;++c) {
                auto s=seq;
                search.mutate(s,i,c);
                if (search.legal(s) && hub.evaluate(p,s).bp>0) {
                    std::cout<<s<<std::endl;
                    return 0;
                }
            }
            return 1;
        }
        rescue::solve_rescue(p,g,hub,now_sec()+std::stod(argv[5]),stop,0,std::stoi(argv[6]),
                             out,{seq},true,static_cast<rescue::Method>(std::stoi(argv[3])));
        std::cout<<out.solved<<" "<<out.bp<<" "<<out.evals<<" "<<out.seq<<std::endl;
        return 0;
    }
    return 2;
}
