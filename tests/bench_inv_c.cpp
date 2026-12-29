// One puzzle per process when an ID is given. The rescue TSV stores the
// warm sequence in its last column. Empty entries are cold starts.
#include "solver_inv_c.hpp"
#include <iostream>
using namespace rnanvil;

int main(int argc, char** argv) {
    if (argc<3 || argc>6) {
        std::cerr<<"Usage: bench_inv_c puzzles.csv seeds.tsv [id [seconds [seed]]]\n";
        return 2;
    }
    auto puzzles=load_puzzles_csv(argv[1]);
    std::ifstream file(argv[2]);
    if (!file) return 2;
    std::map<std::string,std::vector<std::string>> starts;
    std::string line;
    while (std::getline(file,line)) {
        if (!line.empty() && line.back()=='\r') line.pop_back();
        auto tab=line.rfind('\t');
        if (tab!=std::string::npos && tab+1<line.size())
            starts[line.substr(0,line.find('\t'))].push_back(line.substr(tab+1));
    }
    double seconds=argc>4?std::stod(argv[4]):15;
    int seed=argc>5?std::stoi(argv[5]):17;
    EngineHub hub;
    hub.init_default();
    int count=0;
    for (auto& p : puzzles) {
        if (argc>3 && p.id!=argv[3]) continue;
        if (!p.valid || !hub.supports(p)) return 2;
        double start=now_sec();
        auto g=TargetGraph::build(p);
        SolveOutcome out;
        std::atomic<bool> stop(false);
        inv_c::solve_solver_c_full(p,g,hub,start+seconds,stop,0,seed,out,starts[p.id]);
        double elapsed=now_sec()-start;
        if (out.solved) {
            auto ev=hub.evaluate(p,out.seq,true);
            if (!ev.solved || ev.bp!=0) return 3;
        }
        std::cout<<"{\"puzzle_id\":"<<jstr(p.id)<<",\"folder\":"<<jstr(p.folder)
                 <<",\"solved\":"<<(out.solved?"true":"false")<<",\"bp\":"<<(out.seq.empty()?-1:out.bp)
                 <<",\"gap\":"<<out.gap<<",\"evals\":"<<out.evals<<",\"elapsed_s\":"<<elapsed
                 <<",\"stage\":"<<jstr(out.stage)<<",\"sequence\":"<<jstr(out.seq)<<"}"<<std::endl;
        ++count;
    }
    return count?0:2;
}
