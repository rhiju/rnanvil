// Standalone single-process driver. See docs/PORT_INV_DE.md for the sweep.
#include "solver_inv_de.hpp"
#include "json_mini.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

using namespace rnanvil;

int main(int argc, char** argv) try {
    if (argc < 4 || argc > 7 || (std::string(argv[1]) != "d" && std::string(argv[1]) != "e")) {
        std::cerr << "Usage: bench_inv_de d|e CSV SEEDS.tsv|- [ID|all [SECONDS [SEED]]]\n";
        return 2;
    }
    const std::string id = argc > 4 ? argv[4] : "all";
    double seconds = argc > 5 ? std::stod(argv[5]) : 15;
    int seed = argc > 6 ? std::stoi(argv[6]) : 17;
    if (!std::isfinite(seconds) || seconds <= 0) throw std::runtime_error("invalid time budget");
    std::map<std::string,std::vector<std::string>> warm;
    if (std::string(argv[3]) != "-") {
        std::ifstream in(argv[3]);
        if (!in) throw std::runtime_error("cannot open seeds");
        std::string line;
        while (std::getline(in,line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            std::istringstream row(line);
            std::vector<std::string> fields;
            std::string field;
            while (std::getline(row,field,'\t')) fields.push_back(field);
            if (fields.size() < 2 || fields[0] == "puzzle_id") continue;
            if (fields.size() == 5 && line.back() == '\t') continue;
            if (fields.size() != 2 && fields.size() != 6) throw std::runtime_error("invalid seed row");
            if (!fields.back().empty()) warm[fields[0]].push_back(fields.back());
        }
    }
    EngineHub hub;
    hub.init_default();
    int rows = 0;
    for (const auto& p : load_puzzles_csv(argv[2])) {
        if (id != "all" && id != p.id) continue;
        if (!p.valid || !hub.supports(p)) throw std::runtime_error("invalid or unavailable " + p.id);
        auto& init = warm[p.id];
        for (auto& s : init) if (int(s.size()) != p.n || s.find_first_not_of("ACGU") != std::string::npos)
            throw std::runtime_error("invalid seed for " + p.id);
        SolveOutcome out;
        std::atomic<bool> stop{false};
        double start = now_sec();
        auto g = TargetGraph::build(p);
        auto solve = argv[1][0] == 'd' ? inv_de::solve_solver_d_full : inv_de::solve_solver_e_linkage;
        solve(p,g,hub,start+seconds,stop,0,seed,out,init,false);
        out.elapsed_s = now_sec()-start;
        std::cout << "{\"puzzle_id\":" << jstr(p.id) << ",\"solver\":" << jstr(argv[1])
                  << ",\"warm\":" << init.size() << ",\"solved\":" << (out.solved ? "true" : "false")
                  << ",\"bp\":" << (out.seq.empty() ? -1 : out.bp) << ",\"gap\":" << out.gap
                  << ",\"stage\":" << jstr(out.stage) << ",\"elapsed_s\":" << out.elapsed_s
                  << ",\"evals\":" << out.evals << ",\"sequence\":" << jstr(out.seq) << "}\n" << std::flush;
        ++rows;
    }
    if (!rows) throw std::runtime_error("no matching puzzles");
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
