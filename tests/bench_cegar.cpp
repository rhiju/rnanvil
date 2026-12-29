// Single-process driver. Pass a puzzle ID to distribute independent runs.
#include "solver_cegar_lns.hpp"
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>

using namespace rnanvil;

int main(int argc, char** argv) {
    if (argc < 4 || argc > 7 ||
        (std::string(argv[1]) != "motif" && std::string(argv[1]) != "p99")) {
        std::cerr << "Usage: bench_cegar motif|p99 CSV SEEDS.tsv [seconds [seed [id]]]\n";
        return 2;
    }
    const double seconds = argc >= 5 ? std::stod(argv[4]) : 15;
    const int seed = argc >= 6 ? std::stoi(argv[5]) : 17;
    std::ifstream file(argv[3]);
    if (!file) { std::cerr << "Cannot read seeds\n"; return 2; }
    std::map<std::string,std::vector<std::string>> seeds;
    std::map<std::string,std::string> group;
    std::string line;
    while (std::getline(file,line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        std::istringstream row(line);
        std::string id,folder,len,stratum,bp,s;
        std::getline(row,id,'\t');
        std::getline(row,folder,'\t');
        std::getline(row,len,'\t');
        std::getline(row,stratum,'\t');
        std::getline(row,bp,'\t');
        std::getline(row,s,'\t');
        group[id] = stratum;
        if (!s.empty()) {
            if (std::stoi(len) != int(s.size())) return 2;
            seeds[id].push_back(s);
        }
    }

    EngineHub hub;
    hub.init_default();
    int rows = 0;
    for (const auto& p : load_puzzles_csv(argv[2])) {
        if (argc == 7 && p.id != argv[6]) continue;
        if (!p.valid || !hub.supports(p) || p.states.size()!=1 || p.states[0].has_pk) {
            std::cerr << "Unsupported puzzle " << p.id << '\n';
            return 2;
        }
        SolveOutcome out;
        std::atomic<bool> stop(false);
        auto solver = std::string(argv[1]) == "p99" ? cegar_lns::solve_p99_cegar :
                                                    cegar_lns::solve_motif_cegar;
        double start = now_sec();
        auto g = TargetGraph::build(p);
        solver(p,g,hub,start+seconds,stop,0,seed,out,seeds[p.id],false);
        double elapsed = now_sec()-start;
        if (out.solved) {
            auto audit = hub.evaluate(p,out.seq,true);
            if (!audit.solved || audit.bp || out.bp) {
                std::cerr << "Certification failure on " << p.id << '\n';
                return 1;
            }
        }
        std::cout << "{\"puzzle_id\":" << jstr(p.id) << ",\"stratum\":" << jstr(group[p.id])
                  << ",\"solver\":" << jstr(argv[1]) << ",\"length\":" << p.n
                  << ",\"elapsed_s\":" << elapsed << ",\"evals\":" << out.evals
                  << ",\"solved\":" << (out.solved ? "true" : "false")
                  << ",\"bp\":" << (out.seq.empty() ? -1 : out.bp)
                  << ",\"gap\":" << out.gap << ",\"stage\":" << jstr(out.stage)
                  << ",\"sequence\":" << jstr(out.seq) << "}" << std::endl;
        ++rows;
    }
    return rows ? 0 : 2;
}
