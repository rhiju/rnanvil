#include "solver_p94_p100a.hpp"
#include "json_mini.hpp"
#include <fstream>
#include <iostream>
#include <sstream>

using namespace rnanvil;

// One process per puzzle. The survivor TSV has six columns, unlike --init-tsv.
int main(int argc, char** argv) {
    if (argc < 4 || argc > 8) {
        std::cerr << "Usage: bench_p94_au p94|p100a|au_lowgc CSV ID [seconds [seed [TSV|- [--polish-only]]]]\n";
        return 2;
    }
    std::string name = argv[1], id = argv[3];
    double seconds = argc > 4 ? std::stod(argv[4]) : 15;
    int seed = argc > 5 ? std::stoi(argv[5]) : 17;
    bool polish = argc == 8;
    if (polish && std::string(argv[7]) != "--polish-only") return 2;
    auto solve = name == "p94" ? p94_100a::solve_p94 :
                 name == "p100a" ? p94_100a::solve_p100a :
                 name == "au_lowgc" ? p94_100a::solve_au_lowgc : nullptr;
    if (!solve || !(seconds > 0)) return 2;

    std::vector<std::string> init;
    if (argc > 6 && std::string(argv[6]) != "-") {
        std::ifstream input(argv[6]);
        if (!input) return 2;
        std::string line;
        while (std::getline(input, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            std::istringstream row(line);
            std::string field;
            if (!std::getline(row, field, '\t') || field != id) continue;
            for (int k = 1; k < 5; ++k) if (!std::getline(row, field, '\t')) return 2;
            if (std::getline(row, field, '\t') && !field.empty()) init.push_back(field);
        }
    }
    for (const auto& p : load_puzzles_csv(argv[2])) if (p.id == id) {
        EngineHub hub;
        hub.init_default();
        if (!p.valid || !hub.supports(p)) return 2;
        auto graph = TargetGraph::build(p);
        SolveOutcome out;
        std::atomic<bool> stop{false};
        double t = now_sec();
        solve(p, graph, hub, t + seconds, stop, 0, seed, out, init, polish);
        std::cout << "{\"puzzle_id\":" << jstr(id) << ",\"solver\":" << jstr(name)
                  << ",\"seeded\":" << (init.empty() ? "false" : "true")
                  << ",\"solved\":" << (out.solved ? "true" : "false")
                  << ",\"bp\":" << (out.seq.empty() ? -1 : out.bp)
                  << ",\"gap\":" << out.gap << ",\"stage\":" << jstr(out.stage)
                  << ",\"elapsed_s\":" << now_sec() - t << ",\"evals\":" << out.evals
                  << ",\"sequence\":" << jstr(out.seq) << "}\n";
        return 0;
    }
    return 2;
}
