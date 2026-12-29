#include "solver_long_splice.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

// One process per row. A 1-based row number preserves repeated puzzle IDs
// and associates each occurrence with its own six-column survivor record.
int main(int argc,char** argv) try {
    using namespace rnanvil;
    using namespace rnanvil::long_splice;
    if (argc<4 || argc>7) {
        std::cerr<<"usage: bench_long_pk CSV TSV ROW [SECONDS [SEED [cold|warm|polish]]]\n";
        return 2;
    }
    auto puzzles=load_puzzles_csv(argv[1]);
    int row=std::stoi(argv[3]);
    double seconds=argc>4?std::stod(argv[4]):15;
    int seed=argc>5?std::stoi(argv[5]):17;
    string mode=argc>6?argv[6]:"warm";
    if (row<1 || row>int(puzzles.size()) || !(seconds>0 && std::isfinite(seconds)) ||
        (mode!="warm" && mode!="cold" && mode!="polish")) throw std::runtime_error("invalid arguments");
    auto& p=puzzles[row-1];
    std::ifstream file(argv[2]);
    string line;
    for (int i=0;i<row;++i) if (!std::getline(file,line)) throw std::runtime_error("missing TSV row");
    if (!line.empty() && line.back()=='\r') line.pop_back();
    std::istringstream fields(line);
    string id,folder,length,stratum,status,seq;
    for (auto f:{&id,&folder,&length,&stratum,&status})
        if (!std::getline(fields,*f,'\t')) throw std::runtime_error("bad TSV");
    std::getline(fields,seq);
    if (id!=p.id || folder!=p.folder || std::stoi(length)!=p.n ||
        (!seq.empty() && int(seq.size())!=p.n)) throw std::runtime_error("CSV/TSV mismatch");
    Seeds init;
    if (mode!="cold" && !seq.empty()) init.push_back(seq);
    EngineHub hub;
    hub.init_default();
    if (!p.valid || !hub.supports(p)) throw std::runtime_error("invalid or unsupported puzzle "+id);
    auto g=TargetGraph::build(p);
    auto solve=solve_cut_splice;
    if (stratum=="r2_lowlyworm") solve=solve_fragment_switch;
    else if (stratum=="pk_tk") solve=solve_pk_orient;
    else if (stratum!="long_p1_v12") throw std::runtime_error("unexpected stratum");
    SolveOutcome out;
    std::atomic<bool> stop(false);
    double start=now_sec();
    solve(p,g,hub,start+seconds,stop,0,seed,out,init,mode=="polish");
    out.elapsed_s=now_sec()-start;
    if (out.solved) {
        auto ev=hub.evaluate(p,out.seq,true);
        if (!ev.solved || ev.bp || out.bp) throw std::runtime_error("failed certification");
    }
    std::cout<<"{\"row\":"<<row<<",\"puzzle_id\":"<<jstr(id)<<",\"stratum\":"<<jstr(stratum)
             <<",\"length\":"<<p.n<<",\"seeded\":"<<(!init.empty()?"true":"false")
             <<",\"solved\":"<<(out.solved?"true":"false")<<",\"bp\":"<<(out.seq.empty()?-1:out.bp)
             <<",\"gap\":"<<out.gap<<",\"stage\":"<<jstr(out.stage)<<",\"evals\":"<<out.evals
             <<",\"elapsed_s\":"<<out.elapsed_s<<",\"sequence\":"<<jstr(out.seq)<<"}\n";
    return 0;
} catch (const std::exception& e) {
    std::cerr<<e.what()<<'\n';
    return 1;
}
